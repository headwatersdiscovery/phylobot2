"""Drafts of New Job: the form as the user left it, not yet submitted.

New Job's step 2 sends the user to Find homologs; a draft is what makes that a round trip
rather than a fresh start, and "Save draft" keeps one on purpose. My Jobs lists them.

A draft is the posted form, stored as it came (every field's values, in
`<prefix>form.json`), plus the uploads the page can't refill by itself:
- sequence files: their ticked sequences go into the text box, merged as the page merges
  them, so the restored page shows them;
- alignment and tree files: kept beside the form and given back to SubmitForm as `reuse`,
  as a duplicated job's are, unless the user uploads new ones;
- a species table file goes into the species text box if that is empty; a species tree
  file is not kept (the page says so).

Nothing here validates a job: a draft may be half filled in. Restoring only fills the
form (`initial`), and Submit validates everything as ever, so a draft is never a way
around SubmitForm. Consents to send data out (Open Tree, accessions) are never restored:
they are asked again, as for a duplicated job.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from types import SimpleNamespace
from typing import Any

from django import forms as django_forms
from django.db.models import QuerySet
from django.http import HttpRequest, QueryDict
from django.utils.datastructures import MultiValueDict

from phylobot import forms, input_views, storage
from phylobot.models import JobDraft

MAX_DRAFTS = 50  # per user; the oldest past this many are dropped when another is saved
MAX_FIELD_BYTES = 8_000_000  # the stored form, all fields together

# Never kept: the request's own, and consents (asked again on every visit).
NOT_KEPT = {"csrfmiddlewaretoken", "draft", "next", "species_consent", "accession_consent"}
# Fields that describe uploads by file name: meaningless once the files are text or reuse.
FILE_LISTS = {"sequences_listed", "sequences_use", "alignment_listed", "alignment_use"}
KEPT_FILES = {"alignment": "alignment_files", "tree": "tree_files"}  # kind -> form field


class DraftError(Exception):
    """A draft that can't be kept (too large); the message is the user's."""


@dataclass
class Restored:
    """A draft read back: the form's values, its kept uploads, and what it could not keep."""

    data: QueryDict
    reuse: dict[str, list[tuple[str, bytes]]] = field(default_factory=dict)
    dropped: list[str] = field(default_factory=list)


def for_user(user: Any) -> QuerySet[JobDraft]:
    return JobDraft.objects.filter(owner=user)


def owned(user: Any, draft_id: str) -> JobDraft | None:
    """The user's draft with this ID, or None (no such draft, someone else's, or not an
    ID): a draft that was submitted or deleted elsewhere is simply gone."""
    if not draft_id or not forms.is_uuid(str(draft_id)):
        return None
    return for_user(user).filter(id=draft_id).first()


def form_key(draft: JobDraft) -> str:
    return f"{draft.storage_prefix}form.json"


def save(request: HttpRequest, owner: Any, draft: JobDraft | None, limit: int) -> JobDraft:
    """Keep the posted New Job form as `draft` (a new one if None). `limit` is the
    user's per-file upload limit; a larger file is refused, as Submit would refuse it."""
    post, files = request.POST, request.FILES
    data = {k: post.getlist(k) for k in post if k not in NOT_KEPT | FILE_LISTS}
    dropped: list[str] = []
    text = "".join(data.get("sequences_text") or []).strip()
    sequence_files = forms.used_files(files.getlist("sequences_file"), post, "sequences")
    if sequence_files and not text:
        merged = input_views.merged_sequences(request)
        if merged is not None and merged.fasta:
            data["sequences_text"] = [merged.fasta.decode(errors="replace")]
        else:  # repeated names still to resolve: the files as they are, to resolve later
            data["sequences_text"] = [
                b"\n".join(_read(f, limit) for f in sequence_files).decode(errors="replace")
            ]
    table = files.get("species_table_file")
    if table is not None and not "".join(data.get("species_paste") or []).strip():
        data["species_paste"] = [_read(table, limit).decode(errors="replace")]
    if files.get("species_tree_file") is not None:
        dropped.append("species tree")
    uploads: dict[str, list[tuple[str, bytes]]] = {}
    for kind, name in KEPT_FILES.items():
        chosen = files.getlist(name)
        if kind == "alignment":
            chosen = forms.used_files(chosen, post, kind)
        if len(chosen) > forms.MAX_PROVIDED:
            raise DraftError(f"At most {forms.MAX_PROVIDED} of your own {kind}s.")
        if chosen:
            uploads[kind] = [(forms.label_for(f.name or ""), _read(f, limit)) for f in chosen]
    return store(owner, draft, data, uploads, dropped)


def store(
    owner: Any,
    draft: JobDraft | None,
    data: dict[str, list[str]],
    uploads: dict[str, list[tuple[str, bytes]]],
    dropped: list[str] | None = None,
) -> JobDraft:
    """Keep `data` (New Job's fields as a POST carries them) and `uploads` (kind ->
    (label, content), alignment or tree) as `draft`, a new one if None: what `save` does
    with a posted form, and what a page that prepares a job for the user (a simulation's
    "Reconstruct") does with its own."""
    record: dict[str, Any] = {"data": data, "dropped": dropped or []}
    encoded = json.dumps(record).encode()
    if len(encoded) > MAX_FIELD_BYTES:
        raise DraftError("This draft is too large to keep: upload the sequences as files.")
    if draft is None:
        draft = JobDraft(owner=owner)
    draft.name = ("".join(data.get("name") or []))[:100]
    draft.sequence_count = "".join(data.get("sequences_text") or []).count(">")
    draft.save()
    previous = _files(draft)
    for kind, kept in uploads.items():  # new uploads replace that kind's kept files
        for _, key in previous.get(kind, []):
            storage.delete_key(key)
        previous[kind] = []
        for index, (label, content) in enumerate(kept, 1):
            key = f"{draft.storage_prefix}{kind}{index}"
            storage.put_bytes(key, content)
            previous[kind].append((label, key))
    record["files"] = {kind: [list(pair) for pair in pairs] for kind, pairs in previous.items()}
    storage.put_bytes(form_key(draft), json.dumps(record).encode())
    _prune(owner, keep=draft)
    return draft


def default_data() -> dict[str, list[str]]:
    """New Job as it opens, as its POST would carry it: each field's initial value (a
    ticked box "on", an unticked one absent). A draft restores absent fields as empty, so
    a draft built on the server starts from these."""
    out: dict[str, list[str]] = {}
    for name, field_ in forms.SubmitForm.base_fields.items():
        if isinstance(field_, django_forms.FileField) or name in NOT_KEPT:
            continue
        value = field_.initial() if callable(field_.initial) else field_.initial
        if isinstance(field_, django_forms.BooleanField):
            if value:
                out[name] = ["on"]
        elif isinstance(value, list | tuple | set):
            out[name] = [str(v) for v in value]
        elif value is not None:
            out[name] = [str(value)]
    return out


def _read(upload: Any, limit: int) -> bytes:
    if upload.size is not None and upload.size > limit:
        raise DraftError(f"{upload.name}: larger than your limit of {limit:,} bytes per file.")
    upload.seek(0)
    return bytes(upload.read(limit))


def _record(draft: JobDraft) -> dict[str, Any]:
    try:
        record = json.loads(storage.read_bytes(form_key(draft)))
    except Exception:  # never written (a failed save) or unreadable: an empty form
        return {}
    return record if isinstance(record, dict) else {}


def _files(draft: JobDraft) -> dict[str, list[tuple[str, str]]]:
    """Kept uploads: kind -> [(label, storage key)], keys under the draft's own prefix."""
    out: dict[str, list[tuple[str, str]]] = {}
    for kind, pairs in (_record(draft).get("files") or {}).items():
        if kind not in KEPT_FILES or not isinstance(pairs, list):
            continue
        out[kind] = [
            (str(label), str(key))
            for label, key in pairs
            if str(key).startswith(draft.storage_prefix)
        ]
    return out


def load(draft: JobDraft) -> Restored:
    record = _record(draft)
    data = QueryDict(mutable=True)
    for key, values in (record.get("data") or {}).items():
        if isinstance(values, list) and key not in NOT_KEPT:
            data.setlist(str(key), [str(v) for v in values])
    reuse = {
        kind: [(label, storage.read_bytes(key)) for label, key in pairs]
        for kind, pairs in _files(draft).items()
        if pairs
    }
    dropped = [str(d) for d in record.get("dropped") or []]
    return Restored(data, reuse, dropped)


def initial(data: QueryDict) -> dict[str, Any]:
    """New Job's values from a stored form, read by each field's own widget as a POST
    would be (so a box that was unticked stays unticked)."""
    out: dict[str, Any] = {}
    empty: MultiValueDict[str, Any] = MultiValueDict()
    for name, field_ in forms.SubmitForm.base_fields.items():
        if isinstance(field_, django_forms.FileField) or name in NOT_KEPT:
            continue
        out[name] = field_.widget.value_from_datadict(data, empty, name)
    return out


GRIDS = ("candidates", "models", "codon_candidates", "codon_models")


def grids(data: QueryDict) -> dict[str, set[str]]:
    """The model grids' ticks, as the page reads them from a POST."""
    return {grid: set(data.getlist(grid)) for grid in GRIDS}


def as_request(request: HttpRequest, data: QueryDict) -> Any:
    """A stand-in POST of the stored form, for the page's helpers that read one (the
    species table): the stored fields, no files, the same user."""
    return SimpleNamespace(POST=data, FILES=MultiValueDict(), user=request.user)


def delete(draft: JobDraft) -> None:
    storage.delete_prefix(draft.storage_prefix)
    draft.delete()


def _prune(owner: Any, keep: JobDraft) -> None:
    for old in for_user(owner).exclude(id=keep.id)[MAX_DRAFTS - 1 :]:
        delete(old)
