"""Every finished step of this server's successful jobs, with the job's input size, as
TSV on stdout: what `tests/benchmark/fit_jobs.py` refits the work estimate's costs from.

    docker compose exec -T web python manage.py work_timings > tests/benchmark/job_timings.tsv

One row per COMPLETED step (each reserves one CPU, so its run time is its CPU time):
the step, its model where the step has one, the job's sequence count, mean and longest
ungapped length, and what ModelFinder had to work through. Jobs that recorded no input
size, imported jobs and coding-DNA jobs are left out. For jobs submitted before the
longest sequence was recorded, it is read from the job's stored input (one read per job).
No sequence or name leaves: sizes and times only.
"""

import csv
from typing import Any

from django.core.management.base import BaseCommand, CommandParser

from phylobot import catalog, storage, workload
from phylobot.durations import seconds
from phylobot.executors import as_list, candidate_models, coding, esr
from phylobot.models import Job

COLUMNS = [
    "job", "process", "model", "sequences", "length", "longest", "seconds",
    "mf_shortcuts", "mf_matrices", "mf_fitted", "bootstrap", "alrt",
]  # fmt: skip


INPUTS = ("sequences.fasta", "esr/alignment.fasta")  # where jobs keep their sequences


def longest_of(job: Job, size: workload.Size) -> float | None:
    if size.longest is not None:
        return size.longest
    if esr(job.params or {}):  # recorded with the alignment's width as its length
        return size.length
    for name in INPUTS:
        try:
            stored = workload.size_of(storage.read_bytes(f"{job.storage_prefix}inputs/{name}"))
        except Exception:  # not this kind of job, or its files deleted
            continue
        if stored is not None:
            return stored.longest
    return None


def rows(limit: int | None = None) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    jobs = Job.objects.filter(status=Job.Status.SUCCEEDED, imported_at__isnull=True)
    for job in jobs.order_by("-finished_at")[:limit]:
        size = workload.recorded_size(job.input_size or {})
        params = job.params or {}
        if size is None or coding(params):
            continue
        longest = longest_of(job, size)
        if longest is None:
            continue
        builders = as_list(params.get("tree_builders", "iqtree"))
        ticked = [m for m in candidate_models(params) if catalog.is_model(m)]
        shortcuts, matrices, fitted = workload.modelfinder_scope(ticked, "raxml" in builders)
        for task in (job.progress or {}).get("tasks", []):
            if task.get("status") != "COMPLETED":
                continue
            runtime = seconds(task.get("realtime", ""))
            if runtime is None:
                continue
            process, _, tag = str(task.get("name", "")).partition(" (")
            model = tag.rstrip(")").rsplit("/", 1)[-1]
            if process.startswith("ESR_"):  # one model for the whole job
                plan = params.get("esr_of")
                model = str(plan.get("model") or "") if isinstance(plan, dict) else ""
            if not (catalog.is_model(model) or catalog.is_modelfinder(model)):
                model = ""
            out.append({
                "job": str(job.id)[:8], "process": process, "model": model,
                "sequences": size.sequences, "length": round(size.length, 1),
                "longest": round(longest, 1),
                "seconds": round(runtime * int(task.get("cpus") or 1), 3),
                "mf_shortcuts": int(shortcuts), "mf_matrices": matrices, "mf_fitted": fitted,
                "bootstrap": workload.count(params.get("bootstrap")),
                "alrt": workload.count(params.get("alrt")),
            })  # fmt: skip
    return out


class Command(BaseCommand):
    help = "Write this server's step timings, with each job's input size, as TSV."

    def add_arguments(self, parser: CommandParser) -> None:
        parser.add_argument("--limit", type=int, help="most recent jobs only")

    def handle(self, *args: Any, **options: Any) -> None:
        writer = csv.DictWriter(self.stdout, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows(options.get("limit")))
