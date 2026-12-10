"""The Work Estimate page's figure (phylobot.work_chart) and the step timings a refit of
the costs starts from (manage.py work_timings)."""

import csv
import io
import re

import pytest
from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import Client

from phylobot import work_chart, workload
from phylobot.models import Job
from phylobot.modes import local_user

pytestmark = pytest.mark.django_db
SIZE = workload.Size(60, 500, 600)


def job(owner: User, name: str, used_per_unit: float, **fields: object) -> Job:
    units = workload.reference_seconds(fields.get("params") or {}, SIZE) / 60  # type: ignore[arg-type]
    return Job.objects.create(
        owner=owner, name=name, status=Job.Status.SUCCEEDED,
        input_size=workload.size_record(SIZE), cpu_seconds=used_per_unit * units, **fields,
    )  # fmt: skip


def test_the_figure_counts_jobs_near_their_estimate() -> None:
    for i, rate in enumerate((60, 60, 60, 240, 10)):  # the median, 60 s, is 1x
        job(local_user(), f"j{i}", rate)
    jobs = workload.calibration_jobs()
    spu, _ = workload.calibration_of(jobs)
    assert spu is not None and spu == pytest.approx(60)
    figure = work_chart.figure(jobs, spu, {})
    assert figure.jobs == 5 and figure.within == 3  # 4x and 1/6x are outside 2x
    assert len(figure.points) == 5 and sum(int(b.value.split()[0]) for b in figure.bars) == 5
    assert figure.quartiles[0] == pytest.approx(1.0) and figure.quartiles[1] == pytest.approx(1.0)
    assert figure.left < figure.one_x < figure.right
    assert figure.band[0] < figure.one_x < figure.band[1]
    ones = [p for p in figure.points if p.ratio == pytest.approx(1)]
    main = next(line for line in figure.lines if line.main)
    for p in ones:  # on the calibration's line
        t = (p.x - main.x1) / (main.x2 - main.x1)
        assert p.y == pytest.approx(main.y1 + t * (main.y2 - main.y1), abs=0.01)
    assert [label for label, _ in figure.kinds] == ["Ancestors"]


def test_the_page_names_only_the_viewers_own_jobs(client: Client) -> None:
    mine = job(local_user(), "Mine, by name", 60)
    job(User.objects.create_user("bob"), "Bob's secret family", 60)
    job(User.objects.create_user("eve"), "Eve's", 240)
    page = client.get("/settings/work-estimate/").content.decode()
    assert "Estimated Against Used" in page and 'class="work-figure"' in page
    assert "Mine, by name" in page and f"/jobs/{mine.id}/" in page
    assert "Bob&#x27;s secret family" not in page and "Eve" not in page
    assert page.count("Another user&#x27;s job") == 4  # two dots, two table rows
    assert re.search(r"2 of 3 came within 2", " ".join(page.split()))


def test_work_timings_writes_each_finished_step() -> None:
    params = {"aligners": ["mafft"], "candidates": ["LG+G4", "WAG+G4"]}
    progress = {"tasks": [
        {"name": "ALIGN_MAFFT (mafft)", "status": "COMPLETED", "realtime": "12s", "cpus": "1"},
        {"name": "TREE_IQTREE (mafft/LG+G4)", "status": "COMPLETED", "realtime": "1m 3s",
         "cpus": "2"},
        {"name": "MODELFINDER (mafft)", "status": "FAILED", "realtime": "4s", "cpus": "1"},
    ]}  # fmt: skip
    job(local_user(), "timed", 60, params=params, progress=progress)
    Job.objects.create(owner=local_user(), status=Job.Status.SUCCEEDED, params={},
                       progress=progress)  # no input size: left out  # fmt: skip
    out = io.StringIO()
    call_command("work_timings", stdout=out)
    rows = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
    assert [(r["process"], r["model"], r["seconds"]) for r in rows] == [
        ("ALIGN_MAFFT", "", "12.0"), ("TREE_IQTREE", "LG+G4", "126.0"),
    ]  # fmt: skip
    assert rows[0]["sequences"] == "60" and rows[0]["longest"] == "600.0"
    assert rows[0]["mf_matrices"] == "2" and rows[0]["mf_shortcuts"] in ("0", "1")
