"""New Job drafts (phylobot.drafts): saved, continued, carried through Find homologs and
back, listed on My Jobs, and gone once submitted."""

import re
from typing import Any

import pytest
from django.contrib.auth.models import User
from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import Client

from phylobot import searches
from phylobot.homologs import examples, sequences
from phylobot.homologs.remote import Query
from phylobot.models import HomologSearch, Job, JobDraft
from phylobot.modes import local_user
from tests.conftest import FakeStorage

pytestmark = pytest.mark.django_db
FOUR = "".join(f">seq{i}\nMKTAYIAK{'LV'[i % 2]}Q\n" for i in range(4))

# A form as the page posts it, changed from the defaults so a restore can be told apart:
# trees off (so ancestors is off too), a different seed, two aligners, one outgroup.
FORM = {
    "name": "Globins, first pass",
    "seed": "7",
    "sequences_text": FOUR,
    "aligners": ["mafft", "prank"],
    "tree_builders": ["iqtree"],
    "modelfinder": "on",
    "candidates": ["LG+G4", "WAG+G4"],
    "models": ["JTT+G4"],
    "outgroup": ["seq3"],
    "species_consent": "on",  # never kept
    "bootstrap": "1000",
}


def save(client: Client, **fields: Any) -> Any:
    return client.post("/jobs/drafts/save/", {**FORM, **fields})


def the_draft() -> JobDraft:
    return JobDraft.objects.get()


def checked(page: str, name: str, value: str = "") -> bool:
    """Whether the page's checkbox (or radio) name=value is ticked (any value if none)."""
    for tag in re.findall(r"<input[^>]*>", page):
        if f'name="{name}"' in tag and (not value or f'value="{value}"' in tag):
            return " checked" in tag
    raise AssertionError(f"no input {name}={value}")


def test_save_and_continue_restores_every_step(client: Client, fake_storage: FakeStorage) -> None:
    response = save(client)
    draft = the_draft()
    assert response.status_code == 302
    assert response["Location"] == f"/jobs/new/?draft={draft.id}&saved=1"
    assert draft.name == "Globins, first pass" and draft.sequence_count == 4
    page = client.get(response["Location"]).content.decode()
    assert "Draft saved" in page and "Continuing your draft" in page
    assert f'name="draft" value="{draft.id}"' in page
    assert 'value="Globins, first pass"' in page and 'name="seed" value="7"' in page
    assert "&gt;seq0" in page
    assert checked(page, "aligners", "prank") and not checked(page, "aligners", "muscle")
    assert checked(page, "candidates", "WAG+G4") and not checked(page, "candidates", "JTT+G4")
    assert checked(page, "models", "JTT+G4") and not checked(page, "models", "LG+G4")
    assert checked(page, "outgroup", "seq3") and not checked(page, "outgroup", "seq0")
    assert not checked(page, "run_trees")  # unticked stays unticked
    assert checked(page, "modelfinder")
    assert b"species_consent" not in fake_storage.objects[f"{draft.storage_prefix}form.json"]
    # Saving again updates the same draft.
    save(client, draft=str(draft.id), name="Renamed")
    assert JobDraft.objects.count() == 1 and the_draft().name == "Renamed"


def test_new_job_numbers_find_homologs_as_step_two(client: Client) -> None:
    page = client.get("/jobs/new/").content.decode()
    numbers = re.findall(r'<span class="step-number">(\S+)</span> (\S+)', page)
    assert [n for n, _ in numbers] == ["1", "2", "3", "4", "5", "6"]
    assert numbers[1][1] == "Find" and numbers[2][1] == "Sequences"
    assert "Load from Homologs" not in page and "Find homologs of a protein" in page


def test_find_homologs_round_trip_keeps_the_draft(
    client: Client, fake_storage: FakeStorage
) -> None:
    response = save(client, next="homologs")
    draft = the_draft()
    assert response["Location"] == f"/homologs/?draft={draft.id}"
    homologs = client.get(response["Location"]).content.decode()
    assert "Finding sequences for your draft job" in homologs
    assert f'name="draft" value="{draft.id}"' in homologs  # the search form carries it

    search = searches.create(local_user(), Query("M" * 30), "ebi", "uniref90", name="Ime2")
    fake_storage.put_bytes(search.result_key, examples.raw("ime2-ebi"))
    fasta = sequences.to_fasta(examples.sequences("ime2-ebi"))
    fake_storage.put_bytes(search.sequences_key, fasta.encode())
    HomologSearch.objects.filter(id=search.id).update(status=HomologSearch.Status.SUCCEEDED)
    review = client.get(f"/homologs/{search.id}/?draft={draft.id}").content.decode()
    search.refresh_from_db()
    assert search.draft == draft  # remembered, so the review's own links keep it
    assert "sequences in your draft job" in review
    use = re.search(r'<a class="button primary" href="([^"]+)"', review)
    assert use and f"draft={draft.id}" in use.group(1)

    page = client.get(use.group(1).replace("&amp;", "&")).content.decode()
    assert "Step 3 holds 63 sequences from" in page
    assert 'value="Globins, first pass"' in page and 'name="seed" value="7"' in page
    assert checked(page, "aligners", "prank")
    assert "&gt;seq0" not in page  # the hits replace the draft's sequences

    # Opened later from the draft itself: step 2 points at the linked search.
    later = client.get(f"/jobs/new/?draft={draft.id}").content.decode()
    assert "for this draft" in later and "Choose the hits" in later


def test_submitting_a_draft_deletes_it(client: Client, fake_storage: FakeStorage) -> None:
    upload = SimpleUploadedFile("mine.fasta", FOUR.replace("MKTAY", "MKT-AY").encode())
    save(client, alignment_files=upload)
    draft = the_draft()
    assert fake_storage.list_keys(draft.storage_prefix)
    page = " ".join(client.get(f"/jobs/new/?draft={draft.id}").content.decode().split())
    assert "Your uploaded alignment (mine) is kept" in page
    response = client.post(
        "/jobs/new/",
        {**FORM, "draft": str(draft.id), "run_trees": "on", "run_ancestors": "on",
         "codon_search": "on", "outgroup": []},
    )  # fmt: skip
    errors = re.findall(r'<div class="errors">(.*?)</div>', response.content.decode(), re.S)
    assert not errors, errors
    job = Job.objects.get()
    assert response.status_code == 302 and response["Location"] == f"/jobs/{job.id}/"
    assert job.params["alignment_labels"] == ["mine"]  # the kept upload, not uploaded again
    assert not JobDraft.objects.exists() and not fake_storage.list_keys(draft.storage_prefix)
    gone = client.get(f"/jobs/new/?draft={draft.id}").content.decode()
    assert "That draft is gone" in gone


def test_my_jobs_lists_drafts_and_deletes_them(client: Client, fake_storage: FakeStorage) -> None:
    save(client)
    draft = the_draft()
    page = client.get("/jobs/").content.decode()
    assert 'id="drafts"' in page and "Globins, first pass" in page
    assert f"/jobs/new/?draft={draft.id}" in page
    response = client.post(f"/jobs/drafts/{draft.id}/delete/")
    assert response.status_code == 302 and not JobDraft.objects.exists()
    assert 'id="drafts"' not in client.get("/jobs/").content.decode()


def test_others_drafts_are_not_reachable(client: Client, fake_storage: FakeStorage) -> None:
    save(client)
    draft = the_draft()
    JobDraft.objects.filter(id=draft.id).update(owner=User.objects.create_user("other"))
    page = client.get(f"/jobs/new/?draft={draft.id}").content.decode()
    assert "That draft is gone" in page and "Globins, first pass" not in page
    assert client.post(f"/jobs/drafts/{draft.id}/delete/").status_code == 404
    assert "Globins" not in client.get("/jobs/").content.decode()
    # Saving "over" it makes a new draft of one's own instead.
    save(client, draft=str(draft.id))
    assert JobDraft.objects.filter(owner=local_user()).count() == 1
    assert JobDraft.objects.get(id=draft.id).name == "Globins, first pass"


def test_a_large_species_table_still_saves_and_estimates(
    client: Client, fake_storage: FakeStorage
) -> None:
    """New Job posts four species-table fields per sequence and a box per ticked model:
    an 861-hit homolog set posted 3,818 fields, past Django's default 1,000, so Save
    draft, Submit and the work estimate all failed (settings.DATA_UPLOAD_MAX_NUMBER_FIELDS)."""
    names = [f"seq{i}" for i in range(900)]
    table = {"species_for": names, "species_shown": names, "species_query": names,
             "species_taxid": [""] * len(names), "reconcile": "on"}  # fmt: skip
    assert save(client, **table).status_code == 302
    preview = client.post("/preview/", {**FORM, **table, "run_trees": "on"})
    assert preview.status_code == 200 and "work" in preview.content.decode().lower()
