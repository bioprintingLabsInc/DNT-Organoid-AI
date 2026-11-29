"""Thread-safe review storage, decision workflow, and immutable audit logging (Phase C).

Guarantees:
- Append-only immutable audit trail of comments, corrections, and review decisions.
- Non-destructive metadata preservation: original values are never silently overwritten.
- Multi-user concurrency protection using thread-level re-entrant locks and atomic file writes.
- Gatekeeping: Only authorized reviewers/administrators can record approval/rejection.
- Integrity: Approval is blocked if open blocking comments or pending corrections exist.
- Integration: Provides is_dataset_approved_for_processing() for pipeline orchestration checks.
"""

from collections import defaultdict
from collections.abc import Sequence
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import secrets
import threading
from typing import Any

from src.collaboration.auth import AuthenticationManager
from src.collaboration.models import (
    AuditEvent,
    CorrectionStatus,
    ProposedCorrection,
    RecordReviewSummary,
    RecordType,
    ReviewComment,
    ReviewDecision,
    ReviewStatus,
    UserAccount,
    UserRole,
)

logger = logging.getLogger(__name__)


class ReviewStore:
    """Manages dataset and GSM reviews, threaded comments, proposed corrections, and audit trails."""

    def __init__(self, storage_dir: Path | str | None = None):
        """Initialize review store with directory for state files."""
        if storage_dir is not None:
            self.storage_dir = Path(storage_dir)
        else:
            env_dir = os.environ.get("DNT_REVIEW_DIR")
            if env_dir:
                self.storage_dir = Path(env_dir)
            else:
                self.storage_dir = Path("outputs/collaboration")

        self.storage_dir.mkdir(parents=True, exist_ok=True)
        self.state_file = self.storage_dir / "review_records.json"
        self.audit_file = self.storage_dir / "review_audit_log.jsonl"

        self._lock = threading.RLock()
        self._records: dict[str, dict[str, Any]] = defaultdict(lambda: {
            "comments": [],
            "corrections": [],
            "decisions": [],
            "status": ReviewStatus.PENDING_REVIEW.value,
        })
        self._load_state()

    def _make_key(self, record_type: RecordType | str, record_id: str) -> str:
        """Format unique record lookup key."""
        r_type = record_type.value if isinstance(record_type, RecordType) else str(record_type)
        return f"{r_type}::{record_id.strip()}"

    def _load_state(self) -> None:
        """Load active review state from persistent JSON."""
        with self._lock:
            if self.state_file.exists():
                try:
                    with open(self.state_file, "r", encoding="utf-8") as f:
                        data = json.load(f)
                        for key, val in data.items():
                            self._records[key] = {
                                "comments": [ReviewComment.from_dict(c) for c in val.get("comments", [])],
                                "corrections": [ProposedCorrection.from_dict(c) for c in val.get("corrections", [])],
                                "decisions": [ReviewDecision.from_dict(d) for d in val.get("decisions", [])],
                                "status": val.get("status", ReviewStatus.PENDING_REVIEW.value),
                            }
                except Exception as exc:
                    logger.error(f"Failed to load review state from {self.state_file}: {exc}")

    def _save_state(self) -> None:
        """Atomically persist active review state to disk."""
        with self._lock:
            payload = {}
            for key, val in self._records.items():
                payload[key] = {
                    "status": val["status"],
                    "comments": [c.to_dict() for c in val["comments"]],
                    "corrections": [c.to_dict() for c in val["corrections"]],
                    "decisions": [d.to_dict() for d in val["decisions"]],
                }
            temp_file = self.state_file.with_suffix(".tmp")
            with open(temp_file, "w", encoding="utf-8") as f:
                json.dump(payload, f, indent=2)
            temp_file.replace(self.state_file)

    def _append_audit_event(
        self,
        event_type: str,
        record_type: RecordType,
        record_id: str,
        actor: UserAccount,
        details: dict[str, Any],
    ) -> AuditEvent:
        """Append an event to the immutable JSONL audit log."""
        event = AuditEvent(
            event_id=f"evt_{secrets.token_hex(6)}",
            event_type=event_type,
            record_type=record_type,
            record_id=record_id,
            actor_username=actor.username,
            actor_role=actor.role,
            timestamp_utc=datetime.now(timezone.utc).isoformat(),
            details=details,
        )
        line = json.dumps(event.to_dict()) + "\n"
        with self._lock:
            with open(self.audit_file, "a", encoding="utf-8") as f:
                f.write(line)
        return event

    # -------------------------------------------------------------------------
    # Comments
    # -------------------------------------------------------------------------
    def add_comment(
        self,
        record_type: RecordType,
        record_id: str,
        author: UserAccount,
        comment_text: str,
        is_blocking: bool = False,
    ) -> ReviewComment:
        """Add a comment or flag a blocking issue on a dataset or GSM record."""
        text = comment_text.strip()
        if not text:
            raise ValueError("Comment text cannot be empty.")

        key = self._make_key(record_type, record_id)
        now_str = datetime.now(timezone.utc).isoformat()
        comment = ReviewComment(
            comment_id=f"cmt_{secrets.token_hex(6)}",
            record_type=record_type,
            record_id=record_id.strip(),
            author_username=author.username,
            author_role=author.role,
            timestamp_utc=now_str,
            comment_text=text,
            is_blocking_issue=is_blocking,
            resolved=False,
        )

        with self._lock:
            self._records[key]["comments"].append(comment)
            # If a blocking issue is raised on an approved record, revert to CHANGES_REQUESTED
            if is_blocking and self._records[key]["status"] == ReviewStatus.APPROVED.value:
                self._records[key]["status"] = ReviewStatus.CHANGES_REQUESTED.value
            self._save_state()

        self._append_audit_event(
            event_type="COMMENT_ADDED",
            record_type=record_type,
            record_id=record_id,
            actor=author,
            details={
                "comment_id": comment.comment_id,
                "is_blocking_issue": is_blocking,
                "text_snippet": text[:80],
            },
        )
        return comment

    def resolve_comment(
        self,
        record_type: RecordType,
        record_id: str,
        comment_id: str,
        resolver: UserAccount,
    ) -> ReviewComment:
        """Mark an open comment or blocking issue as resolved."""
        key = self._make_key(record_type, record_id)
        with self._lock:
            rec = self._records.get(key)
            if not rec:
                raise KeyError(f"Record {key} not found.")

            target_cmt = next((c for c in rec["comments"] if c.comment_id == comment_id), None)
            if not target_cmt:
                raise KeyError(f"Comment {comment_id} not found on record {key}.")

            now_str = datetime.now(timezone.utc).isoformat()
            target_cmt.resolved = True
            target_cmt.resolved_by = resolver.username
            target_cmt.resolved_at_utc = now_str
            self._save_state()

        self._append_audit_event(
            event_type="COMMENT_RESOLVED",
            record_type=record_type,
            record_id=record_id,
            actor=resolver,
            details={"comment_id": comment_id},
        )
        return target_cmt

    # -------------------------------------------------------------------------
    # Proposed Corrections
    # -------------------------------------------------------------------------
    def propose_correction(
        self,
        record_type: RecordType,
        record_id: str,
        author: UserAccount,
        field_name: str,
        original_value: Any,
        proposed_value: Any,
        rationale: str,
        evidence_reference: str,
    ) -> ProposedCorrection:
        """Submit a non-destructive metadata field correction with evidence link.

        Original record remains intact; the correction is stored in pending review state.
        """
        f_name = field_name.strip()
        rat = rationale.strip()
        ev_ref = evidence_reference.strip()

        if not f_name:
            raise ValueError("Field name cannot be empty.")
        if not rat:
            raise ValueError("Correction rationale must be provided.")
        if not ev_ref:
            raise ValueError("Evidence reference (e.g. PubMed ID, GEO accession, DOI) is mandatory.")

        key = self._make_key(record_type, record_id)
        now_str = datetime.now(timezone.utc).isoformat()

        corr = ProposedCorrection(
            correction_id=f"cor_{secrets.token_hex(6)}",
            record_type=record_type,
            record_id=record_id.strip(),
            field_name=f_name,
            original_value=original_value,
            proposed_value=proposed_value,
            rationale=rat,
            evidence_reference=ev_ref,
            author_username=author.username,
            author_role=author.role,
            timestamp_utc=now_str,
            status=CorrectionStatus.PENDING,
        )

        with self._lock:
            self._records[key]["corrections"].append(corr)
            # A pending proposed correction on an approved record requires re-review
            if self._records[key]["status"] == ReviewStatus.APPROVED.value:
                self._records[key]["status"] = ReviewStatus.CHANGES_REQUESTED.value
            self._save_state()

        self._append_audit_event(
            event_type="CORRECTION_PROPOSED",
            record_type=record_type,
            record_id=record_id,
            actor=author,
            details={
                "correction_id": corr.correction_id,
                "field_name": f_name,
                "original_value": original_value,
                "proposed_value": proposed_value,
                "evidence_reference": ev_ref,
            },
        )
        return corr

    def decide_correction(
        self,
        record_type: RecordType,
        record_id: str,
        correction_id: str,
        reviewer: UserAccount,
        accept: bool,
        review_notes: str = "",
    ) -> ProposedCorrection:
        """Reviewer decision on a proposed correction (ACCEPT or REJECT)."""
        if reviewer.role not in (UserRole.REVIEWER, UserRole.ADMINISTRATOR):
            raise PermissionError("Only a Reviewer or Administrator can decide proposed corrections.")

        key = self._make_key(record_type, record_id)
        with self._lock:
            rec = self._records.get(key)
            if not rec:
                raise KeyError(f"Record {key} not found.")

            corr = next((c for c in rec["corrections"] if c.correction_id == correction_id), None)
            if not corr:
                raise KeyError(f"Correction {correction_id} not found on record {key}.")

            now_str = datetime.now(timezone.utc).isoformat()
            corr.status = CorrectionStatus.ACCEPTED if accept else CorrectionStatus.REJECTED
            corr.reviewed_by = reviewer.username
            corr.reviewed_at_utc = now_str
            corr.review_notes = review_notes.strip()
            self._save_state()

        self._append_audit_event(
            event_type="CORRECTION_DECIDED",
            record_type=record_type,
            record_id=record_id,
            actor=reviewer,
            details={
                "correction_id": correction_id,
                "decision": corr.status.value,
                "field_name": corr.field_name,
                "review_notes": review_notes,
            },
        )
        return corr

    # -------------------------------------------------------------------------
    # Formal Review Decisions & Approvals
    # -------------------------------------------------------------------------
    def record_decision(
        self,
        record_type: RecordType,
        record_id: str,
        reviewer: UserAccount,
        decision: ReviewStatus | str,
        justification: str,
        force_unresolved: bool = False,
    ) -> ReviewDecision:
        """Record a formal review decision (PENDING_REVIEW, CHANGES_REQUESTED, APPROVED, REJECTED).

        Integrity requirement:
        If decision is APPROVED, checks that:
        1. No open, unresolved blocking comments exist.
        2. No pending proposed corrections exist.
        Unless force_unresolved is True (requiring Administrator role).
        """
        if reviewer.role not in (UserRole.REVIEWER, UserRole.ADMINISTRATOR):
            raise PermissionError("Only a Reviewer or Administrator can approve, reject, or request changes on records.")

        decision_enum = ReviewStatus(decision) if isinstance(decision, str) else decision
        just = justification.strip()
        if not just:
            raise ValueError("A formal scientific justification must be provided for review decisions.")

        key = self._make_key(record_type, record_id)

        with self._lock:
            rec = self._records[key]

            # Integrity check on approval
            unresolved_blockers = [c for c in rec["comments"] if c.is_blocking_issue and not c.resolved]
            pending_corrs = [c for c in rec["corrections"] if c.status == CorrectionStatus.PENDING]
            total_unresolved = len(unresolved_blockers) + len(pending_corrs)

            if decision_enum == ReviewStatus.APPROVED and total_unresolved > 0:
                if not (force_unresolved and reviewer.role == UserRole.ADMINISTRATOR):
                    raise ValueError(
                        f"Cannot APPROVE record: {len(unresolved_blockers)} open blocking comment(s) and "
                        f"{len(pending_corrs)} pending correction(s) must be addressed before approval."
                    )

            now_str = datetime.now(timezone.utc).isoformat()
            decision_obj = ReviewDecision(
                decision_id=f"dec_{secrets.token_hex(6)}",
                record_type=record_type,
                record_id=record_id.strip(),
                decision=decision_enum,
                reviewer_username=reviewer.username,
                reviewer_role=reviewer.role,
                timestamp_utc=now_str,
                justification=just,
                unresolved_issues_count=total_unresolved,
            )

            rec["decisions"].append(decision_obj)
            rec["status"] = decision_enum.value
            self._save_state()

        self._append_audit_event(
            event_type="REVIEW_DECIDED",
            record_type=record_type,
            record_id=record_id,
            actor=reviewer,
            details={
                "decision": decision_enum.value,
                "justification": just,
                "unresolved_issues_count": total_unresolved,
            },
        )
        return decision_obj

    # -------------------------------------------------------------------------
    # Queries and Summaries
    # -------------------------------------------------------------------------
    # Documented baseline status from completed v21 verification
    V21_VERIFIED_APPROVED = {
        "GSE115205", "GSE166297", "GSE171566", "GSE186814", "GSE187006",
        "GSE209962", "GSE210682", "GSE213302", "GSE222509", "GSE232218",
        "GSE232669", "GSE234766", "GSE234767", "GSE241071", "GSE252522",
        "GSE262517", "GSE275931", "GSE286054", "GSE304103", "GSE315127",
        "GSE316010", "GSE324518", "GSE335920", "GSE335985", "GSE348515",
    }
    V21_DOCUMENTED_OPEN_ISSUES = {
        "GSE126750": "Unresolved IL-1β treatment-control design; cytokine excluded from single-chemical DNT",
        "GSE169751": "E-group control exists, but n=1; key needs correction",
        "GSE274212": "Mixture has same two vehicle controls; excluded from single-chemical training",
        "GSE294524": "Age/protocol control linkage addressed; confirm treatment age vs mock group before promotion",
    }
    V21_DOCUMENTED_EXCLUSIONS = {
        "GSE126786": "403 singletons without paired controls; permanently excluded from training",
        "GSE189534": "Control repository source only (8 Veh-Acu controls)",
        "GSE129241": "Divergent non-standard differentiation protocol",
        "GSE157676": "Single biological replicate cohort (n=1 per condition)",
        "GSE263394": "Single biological replicate cohort",
    }

    def get_record_summary(self, record_type: RecordType, record_id: str) -> RecordReviewSummary:
        """Compile status summary for a specific record.

        Reuses documented v21 verification decisions so verified datasets do not
        revert to PENDING REVIEW, while preserving genuine open issues.
        """
        key = self._make_key(record_type, record_id)
        r_id = record_id.strip()

        with self._lock:
            rec = self._records.get(key, {"comments": [], "corrections": [], "decisions": [], "status": None})
            comments: list[ReviewComment] = rec.get("comments", [])
            corrections: list[ProposedCorrection] = rec.get("corrections", [])
            decisions: list[ReviewDecision] = rec.get("decisions", [])

            latest_dec = decisions[-1] if decisions else None
            unresolved_blockers = sum(1 for c in comments if c.is_blocking_issue and not c.resolved)
            pending_corrs = sum(1 for c in corrections if c.status == CorrectionStatus.PENDING)
            accepted_corrs = sum(1 for c in corrections if c.status == CorrectionStatus.ACCEPTED)
            rejected_corrs = sum(1 for c in corrections if c.status == CorrectionStatus.REJECTED)

            # Determine effective review status:
            # 1. If explicit review decision exists, use it
            if latest_dec is not None:
                status_val = latest_dec.decision
                # Revert to CHANGES_REQUESTED if a new blocking comment or correction was added post-approval
                new_blockers = [c for c in comments if c.is_blocking_issue and not c.resolved and c.timestamp_utc > latest_dec.timestamp_utc]
                new_corrs = [c for c in corrections if c.status == CorrectionStatus.PENDING and c.timestamp_utc > latest_dec.timestamp_utc]
                if status_val == ReviewStatus.APPROVED and (new_blockers or new_corrs):
                    status_val = ReviewStatus.CHANGES_REQUESTED
            elif rec.get("status") is not None and rec["status"] != ReviewStatus.PENDING_REVIEW.value:
                status_val = ReviewStatus(rec["status"])
            else:
                # 2. Derive baseline from authoritative v21 verification records
                if record_type == RecordType.DATASET:
                    if r_id in self.V21_DOCUMENTED_OPEN_ISSUES:
                        status_val = ReviewStatus.CHANGES_REQUESTED
                    elif r_id in self.V21_DOCUMENTED_EXCLUSIONS:
                        status_val = ReviewStatus.REJECTED
                    elif r_id in self.V21_VERIFIED_APPROVED:
                        status_val = ReviewStatus.APPROVED
                    else:
                        status_val = ReviewStatus.PENDING_REVIEW
                else:
                    status_val = ReviewStatus.PENDING_REVIEW

                # If new unaddressed blockers or pending corrections were added to baseline
                if unresolved_blockers > 0 or pending_corrs > 0:
                    status_val = ReviewStatus.CHANGES_REQUESTED

            last_update = ""
            if decisions:
                last_update = decisions[-1].timestamp_utc
            elif comments:
                last_update = comments[-1].timestamp_utc
            elif corrections:
                last_update = corrections[-1].timestamp_utc

            return RecordReviewSummary(
                record_type=record_type,
                record_id=r_id,
                status=status_val,
                latest_decision=latest_dec,
                total_comments=len(comments),
                unresolved_blocking_issues=unresolved_blockers,
                pending_corrections=pending_corrs,
                accepted_corrections=accepted_corrs,
                rejected_corrections=rejected_corrs,
                last_updated_utc=last_update,
            )

    def get_comments(self, record_type: RecordType, record_id: str) -> list[ReviewComment]:
        """Get all comments for a record."""
        key = self._make_key(record_type, record_id)
        with self._lock:
            return list(self._records.get(key, {}).get("comments", []))

    def get_corrections(self, record_type: RecordType, record_id: str) -> list[ProposedCorrection]:
        """Get all proposed corrections for a record."""
        key = self._make_key(record_type, record_id)
        with self._lock:
            return list(self._records.get(key, {}).get("corrections", []))

    def get_decisions(self, record_type: RecordType, record_id: str) -> list[ReviewDecision]:
        """Get all formal decisions for a record."""
        key = self._make_key(record_type, record_id)
        with self._lock:
            return list(self._records.get(key, {}).get("decisions", []))

    def get_audit_trail(
        self,
        record_type: RecordType | None = None,
        record_id: str | None = None,
    ) -> list[AuditEvent]:
        """Read chronological immutable audit log entries with optional filtering."""
        with self._lock:
            events = []
            if not self.audit_file.exists():
                return events

            with open(self.audit_file, "r", encoding="utf-8") as f:
                for line in f:
                    if line.strip():
                        try:
                            d = json.loads(line)
                            ev = AuditEvent.from_dict(d)
                            if record_type and ev.record_type != record_type:
                                continue
                            if record_id and ev.record_id != record_id.strip():
                                continue
                            events.append(ev)
                        except Exception:
                            pass
            return events

    def is_dataset_approved_for_processing(self, dataset_id: str) -> bool:
        """Check whether a dataset has been formally APPROVED by the research team."""
        summary = self.get_record_summary(RecordType.DATASET, dataset_id)
        return summary.status == ReviewStatus.APPROVED
