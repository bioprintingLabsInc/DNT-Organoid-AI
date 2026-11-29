"""Data models and schemas for Research Team Collaboration and Dataset Review (Phase C).

Defines strongly-typed domain representations for:
- User accounts and role-based permissions (Administrator, Reviewer, Researcher)
- Dataset and GSM sample review workflows
- Non-destructive comments and proposed corrections with evidence links
- Governed approval/rejection decisions with blocker tracking
- Append-only immutable audit events
"""

from dataclasses import asdict, dataclass, field
from enum import Enum
import time
from typing import Any


class UserRole(str, Enum):
    """Hierarchical research team roles."""

    ADMINISTRATOR = "administrator"  # Full user management and review authority
    REVIEWER = "reviewer"            # Can review, approve, reject, comment, propose/accept corrections
    RESEARCHER = "researcher"        # Can inspect, comment, and propose corrections (cannot approve/reject)


class ReviewStatus(str, Enum):
    """Governed dataset/GSM review approval statuses."""

    PENDING_REVIEW = "PENDING_REVIEW"
    CHANGES_REQUESTED = "CHANGES_REQUESTED"
    APPROVED = "APPROVED"
    REJECTED = "REJECTED"


class RecordType(str, Enum):
    """Target entities for review annotations."""

    DATASET = "DATASET"
    GSM_SAMPLE = "GSM_SAMPLE"
    COMPARISON = "COMPARISON"


class CorrectionStatus(str, Enum):
    """Lifecycle status of proposed metadata corrections."""

    PENDING = "PENDING"
    ACCEPTED = "ACCEPTED"
    REJECTED = "REJECTED"


@dataclass(frozen=True)
class UserAccount:
    """Authenticated research team member account.

    Credentials and salt are stored securely; passwords never stored in plaintext.
    """

    username: str
    role: UserRole
    password_hash: str
    salt: str
    email: str = ""
    created_at_utc: str = ""
    is_active: bool = True

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["role"] = self.role.value
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "UserAccount":
        role_val = data.get("role", "researcher")
        role = UserRole(role_val) if role_val in UserRole._value2member_map_ else UserRole.RESEARCHER
        return cls(
            username=str(data["username"]),
            role=role,
            password_hash=str(data["password_hash"]),
            salt=str(data["salt"]),
            email=str(data.get("email", "")),
            created_at_utc=str(data.get("created_at_utc", "")),
            is_active=bool(data.get("is_active", True)),
        )


@dataclass
class ReviewComment:
    """Threaded commentary on a dataset, GSM sample, or comparison record."""

    comment_id: str
    record_type: RecordType
    record_id: str
    author_username: str
    author_role: UserRole
    timestamp_utc: str
    comment_text: str
    is_blocking_issue: bool = False
    resolved: bool = False
    resolved_by: str | None = None
    resolved_at_utc: str | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["record_type"] = self.record_type.value
        d["author_role"] = self.author_role.value
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ReviewComment":
        return cls(
            comment_id=str(data["comment_id"]),
            record_type=RecordType(data["record_type"]),
            record_id=str(data["record_id"]),
            author_username=str(data["author_username"]),
            author_role=UserRole(data["author_role"]),
            timestamp_utc=str(data["timestamp_utc"]),
            comment_text=str(data["comment_text"]),
            is_blocking_issue=bool(data.get("is_blocking_issue", False)),
            resolved=bool(data.get("resolved", False)),
            resolved_by=data.get("resolved_by"),
            resolved_at_utc=data.get("resolved_at_utc"),
        )


@dataclass
class ProposedCorrection:
    """Non-destructive proposed metadata field correction with evidence link."""

    correction_id: str
    record_type: RecordType
    record_id: str
    field_name: str
    original_value: Any
    proposed_value: Any
    rationale: str
    evidence_reference: str  # PubMed ID, GEO link, DOI, or publication citation
    author_username: str
    author_role: UserRole
    timestamp_utc: str
    status: CorrectionStatus = CorrectionStatus.PENDING
    reviewed_by: str | None = None
    reviewed_at_utc: str | None = None
    review_notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["record_type"] = self.record_type.value
        d["author_role"] = self.author_role.value
        d["status"] = self.status.value
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ProposedCorrection":
        return cls(
            correction_id=str(data["correction_id"]),
            record_type=RecordType(data["record_type"]),
            record_id=str(data["record_id"]),
            field_name=str(data["field_name"]),
            original_value=data.get("original_value"),
            proposed_value=data.get("proposed_value"),
            rationale=str(data.get("rationale", "")),
            evidence_reference=str(data.get("evidence_reference", "")),
            author_username=str(data["author_username"]),
            author_role=UserRole(data["author_role"]),
            timestamp_utc=str(data["timestamp_utc"]),
            status=CorrectionStatus(data.get("status", "PENDING")),
            reviewed_by=data.get("reviewed_by"),
            reviewed_at_utc=data.get("reviewed_at_utc"),
            review_notes=str(data.get("review_notes", "")),
        )


@dataclass
class ReviewDecision:
    """Formal approval, change request, or rejection decision recorded by a reviewer."""

    decision_id: str
    record_type: RecordType
    record_id: str
    decision: ReviewStatus
    reviewer_username: str
    reviewer_role: UserRole
    timestamp_utc: str
    justification: str
    unresolved_issues_count: int = 0

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["record_type"] = self.record_type.value
        d["decision"] = self.decision.value
        d["reviewer_role"] = self.reviewer_role.value
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ReviewDecision":
        return cls(
            decision_id=str(data["decision_id"]),
            record_type=RecordType(data["record_type"]),
            record_id=str(data["record_id"]),
            decision=ReviewStatus(data["decision"]),
            reviewer_username=str(data["reviewer_username"]),
            reviewer_role=UserRole(data["reviewer_role"]),
            timestamp_utc=str(data["timestamp_utc"]),
            justification=str(data.get("justification", "")),
            unresolved_issues_count=int(data.get("unresolved_issues_count", 0)),
        )


@dataclass(frozen=True)
class AuditEvent:
    """Append-only immutable audit event record."""

    event_id: str
    event_type: str  # COMMENT_ADDED, COMMENT_RESOLVED, CORRECTION_PROPOSED, CORRECTION_DECIDED, REVIEW_DECIDED
    record_type: RecordType
    record_id: str
    actor_username: str
    actor_role: UserRole
    timestamp_utc: str
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["record_type"] = self.record_type.value
        d["actor_role"] = self.actor_role.value
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "AuditEvent":
        return cls(
            event_id=str(data["event_id"]),
            event_type=str(data["event_type"]),
            record_type=RecordType(data["record_type"]),
            record_id=str(data["record_id"]),
            actor_username=str(data["actor_username"]),
            actor_role=UserRole(data["actor_role"]),
            timestamp_utc=str(data["timestamp_utc"]),
            details=dict(data.get("details", {})),
        )


@dataclass
class RecordReviewSummary:
    """Aggregated status summary for a dataset or GSM sample."""

    record_type: RecordType
    record_id: str
    status: ReviewStatus = ReviewStatus.PENDING_REVIEW
    latest_decision: ReviewDecision | None = None
    total_comments: int = 0
    unresolved_blocking_issues: int = 0
    pending_corrections: int = 0
    accepted_corrections: int = 0
    rejected_corrections: int = 0
    last_updated_utc: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "record_type": self.record_type.value,
            "record_id": self.record_id,
            "status": self.status.value,
            "latest_decision": self.latest_decision.to_dict() if self.latest_decision else None,
            "total_comments": self.total_comments,
            "unresolved_blocking_issues": self.unresolved_blocking_issues,
            "pending_corrections": self.pending_corrections,
            "accepted_corrections": self.accepted_corrections,
            "rejected_corrections": self.rejected_corrections,
            "last_updated_utc": self.last_updated_utc,
        }
