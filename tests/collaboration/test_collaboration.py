"""Comprehensive test suite for Research Team Collaboration and Dataset Review (Phase C).

Tests:
1. PBKDF2 password hashing, salting, and verification.
2. AuthenticationManager user provisioning, credentials verification, role permissions.
3. ReviewStore thread-safety, atomic persistence, and immutable JSONL audit logging.
4. Non-destructive comments, blocking issues, and resolution.
5. Non-destructive proposed corrections with mandatory evidence references (PMID/GEO/DOI).
6. Reviewer/Admin correction decisions (accept/reject) and permission enforcement.
7. Governed review decisions (APPROVED, CHANGES_REQUESTED, REJECTED), blocker checking.
8. Baseline status inheritance for authoritative v21 verification records.
9. Pipeline integration gate: is_dataset_approved_for_processing().
10. Multi-threaded concurrency safety.
"""

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tempfile
import pytest

from src.collaboration.auth import (
    AuthenticationManager,
    hash_password,
    verify_password,
)
from src.collaboration.models import (
    CorrectionStatus,
    RecordType,
    ReviewStatus,
    UserAccount,
    UserRole,
)
from src.collaboration.store import ReviewStore


# =============================================================================
# 1. Password Hashing and Verification Tests
# =============================================================================
def test_password_hashing_and_verification():
    raw_password = "SuperSecretResearchPassword!2026"
    pwd_hash, salt = hash_password(raw_password)

    assert len(salt) == 32  # 16 bytes hex
    assert len(pwd_hash) == 64  # SHA-256 hex
    assert verify_password(raw_password, salt, pwd_hash) is True
    assert verify_password("WrongPassword123", salt, pwd_hash) is False
    assert verify_password("", salt, pwd_hash) is False


def test_password_hashing_unique_salts():
    pwd = "IdenticalPassword"
    hash1, salt1 = hash_password(pwd)
    hash2, salt2 = hash_password(pwd)

    assert salt1 != salt2
    assert hash1 != hash2
    assert verify_password(pwd, salt1, hash1) is True
    assert verify_password(pwd, salt2, hash2) is True


# =============================================================================
# 2. AuthenticationManager Tests
# =============================================================================
@pytest.fixture
def temp_auth_manager():
    with tempfile.TemporaryDirectory() as tmpdir:
        storage_file = Path(tmpdir) / "users.json"
        auth_mgr = AuthenticationManager(storage_path=storage_file)
        yield auth_mgr, storage_file


def test_auth_manager_bootstrap_and_login(temp_auth_manager):
    auth_mgr, storage_file = temp_auth_manager
    assert auth_mgr.list_users() == []

    # Provision administrator
    admin = auth_mgr.provision_user("admin_user", "AdminPass123!", UserRole.ADMINISTRATOR, email="admin@lab.org")
    assert admin.username == "admin_user"
    assert admin.role == UserRole.ADMINISTRATOR
    assert admin.email == "admin@lab.org"

    # Verify login
    logged_in = auth_mgr.authenticate("admin_user", "AdminPass123!")
    assert logged_in is not None
    assert logged_in.username == "admin_user"
    assert logged_in.role == UserRole.ADMINISTRATOR

    # Bad password
    assert auth_mgr.authenticate("admin_user", "WrongPass") is None
    # Unknown user
    assert auth_mgr.authenticate("unknown_user", "AdminPass123!") is None

    # Verify persistent storage
    assert storage_file.exists()
    reloaded_mgr = AuthenticationManager(storage_path=storage_file)
    assert len(reloaded_mgr.list_users()) == 1
    assert reloaded_mgr.authenticate("admin_user", "AdminPass123!") is not None


def test_auth_manager_duplicate_user_rejected(temp_auth_manager):
    auth_mgr, _ = temp_auth_manager
    auth_mgr.provision_user("scientist1", "Pass123!", UserRole.RESEARCHER)

    with pytest.raises(ValueError, match="already exists"):
        auth_mgr.provision_user("scientist1", "Pass456!", UserRole.REVIEWER)


def test_auth_manager_role_permissions(temp_auth_manager):
    auth_mgr, _ = temp_auth_manager
    admin = auth_mgr.provision_user("admin", "P12345678!", UserRole.ADMINISTRATOR)
    reviewer = auth_mgr.provision_user("reviewer", "P22345678!", UserRole.REVIEWER, creator=admin)
    researcher = auth_mgr.provision_user("researcher", "P32345678!", UserRole.RESEARCHER, creator=admin)

    # Admin permissions
    assert auth_mgr.check_permission(admin, "can_approve") is True
    assert auth_mgr.check_permission(admin, "can_manage_users") is True
    assert auth_mgr.check_permission(admin, "can_decide_corrections") is True

    # Reviewer permissions
    assert auth_mgr.check_permission(reviewer, "can_approve") is True
    assert auth_mgr.check_permission(reviewer, "can_manage_users") is False
    assert auth_mgr.check_permission(reviewer, "can_decide_corrections") is True

    # Researcher permissions (read, comment, propose, but CANNOT approve or decide corrections)
    assert auth_mgr.check_permission(researcher, "can_view") is True
    assert auth_mgr.check_permission(researcher, "can_comment") is True
    assert auth_mgr.check_permission(researcher, "can_propose_corrections") is True
    assert auth_mgr.check_permission(researcher, "can_approve") is False
    assert auth_mgr.check_permission(researcher, "can_reject") is False
    assert auth_mgr.check_permission(researcher, "can_decide_corrections") is False


# =============================================================================
# 3. ReviewStore Baseline Inheritance Tests
# =============================================================================
@pytest.fixture
def temp_review_store():
    with tempfile.TemporaryDirectory() as tmpdir:
        store = ReviewStore(storage_dir=tmpdir)
        yield store, Path(tmpdir)


def test_v21_baseline_status_inheritance(temp_review_store):
    store, _ = temp_review_store

    # 1. Verified eligible datasets default to APPROVED without resetting
    assert store.is_dataset_approved_for_processing("GSE115205") is True
    assert store.is_dataset_approved_for_processing("GSE232218") is True
    assert store.is_dataset_approved_for_processing("GSE335920") is True

    s_gse115205 = store.get_record_summary(RecordType.DATASET, "GSE115205")
    assert s_gse115205.status == ReviewStatus.APPROVED

    # 2. Documented v21 open issues default to CHANGES_REQUESTED
    assert store.is_dataset_approved_for_processing("GSE126750") is False
    s_open = store.get_record_summary(RecordType.DATASET, "GSE126750")
    assert s_open.status == ReviewStatus.CHANGES_REQUESTED

    # 3. Documented v21 exclusions default to REJECTED
    assert store.is_dataset_approved_for_processing("GSE126786") is False
    s_excl = store.get_record_summary(RecordType.DATASET, "GSE126786")
    assert s_excl.status == ReviewStatus.REJECTED

    # 4. Unknown/new dataset defaults to PENDING_REVIEW
    assert store.is_dataset_approved_for_processing("GSE999999") is False
    s_new = store.get_record_summary(RecordType.DATASET, "GSE999999")
    assert s_new.status == ReviewStatus.PENDING_REVIEW


# =============================================================================
# 4. Comments, Blocking Issues, and Resolution Tests
# =============================================================================
def test_comments_and_blocking_issues(temp_review_store):
    store, tmpdir = temp_review_store
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")

    # Add regular discussion comment
    cmt1 = store.add_comment(
        record_type=RecordType.DATASET,
        record_id="GSE232218",
        author=researcher,
        comment_text="Verified organoid age: Day 35 cortical spheroids.",
        is_blocking=False,
    )
    assert cmt1.resolved is False
    assert cmt1.is_blocking_issue is False

    # Check summary: GSE232218 is still APPROVED
    s1 = store.get_record_summary(RecordType.DATASET, "GSE232218")
    assert s1.status == ReviewStatus.APPROVED
    assert s1.total_comments == 1
    assert s1.unresolved_blocking_issues == 0

    # Add a BLOCKING issue
    cmt2 = store.add_comment(
        record_type=RecordType.DATASET,
        record_id="GSE232218",
        author=researcher,
        comment_text="Blocking: Vehicle control GSM7068221 has sequencing depth discrepancy.",
        is_blocking=True,
    )
    assert cmt2.is_blocking_issue is True

    # Blocking comment reverts status to CHANGES_REQUESTED
    s2 = store.get_record_summary(RecordType.DATASET, "GSE232218")
    assert s2.status == ReviewStatus.CHANGES_REQUESTED
    assert s2.unresolved_blocking_issues == 1
    assert store.is_dataset_approved_for_processing("GSE232218") is False

    # Resolve the blocking comment
    store.resolve_comment(
        record_type=RecordType.DATASET,
        record_id="GSE232218",
        comment_id=cmt2.comment_id,
        resolver=reviewer,
    )

    s3 = store.get_record_summary(RecordType.DATASET, "GSE232218")
    assert s3.unresolved_blocking_issues == 0


# =============================================================================
# 5. Proposed Corrections and Review Decisions
# =============================================================================
def test_proposed_corrections_workflow(temp_review_store):
    store, _ = temp_review_store
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")

    # Researcher proposes metadata correction with mandatory evidence reference
    corr = store.propose_correction(
        record_type=RecordType.DATASET,
        record_id="GSE115205",
        author=researcher,
        field_name="exposure_duration_hours",
        original_value=24,
        proposed_value=48,
        rationale="Methods section indicates second dose administered at 24h, total incubation 48h.",
        evidence_reference="PMID:30123456, Page 4, Section 2.3",
    )
    assert corr.status == CorrectionStatus.PENDING
    assert corr.original_value == 24
    assert corr.proposed_value == 48

    # Pending correction moves status to CHANGES_REQUESTED
    s1 = store.get_record_summary(RecordType.DATASET, "GSE115205")
    assert s1.status == ReviewStatus.CHANGES_REQUESTED
    assert s1.pending_corrections == 1

    # Unauthorized role (researcher) cannot decide correction
    with pytest.raises(PermissionError, match="Only a Reviewer or Administrator"):
        store.decide_correction(
            record_type=RecordType.DATASET,
            record_id="GSE115205",
            correction_id=corr.correction_id,
            reviewer=researcher,
            accept=True,
        )

    # Reviewer accepts correction
    decided_corr = store.decide_correction(
        record_type=RecordType.DATASET,
        record_id="GSE115205",
        correction_id=corr.correction_id,
        reviewer=reviewer,
        accept=True,
        review_notes="Verified against publication figure 2 caption.",
    )
    assert decided_corr.status == CorrectionStatus.ACCEPTED

    s2 = store.get_record_summary(RecordType.DATASET, "GSE115205")
    assert s2.pending_corrections == 0
    assert s2.accepted_corrections == 1


def test_proposed_correction_missing_evidence_rejected(temp_review_store):
    store, _ = temp_review_store
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")

    with pytest.raises(ValueError, match="Evidence reference"):
        store.propose_correction(
            record_type=RecordType.DATASET,
            record_id="GSE115205",
            author=researcher,
            field_name="chemical_name",
            original_value="Valproic Acid",
            proposed_value="VPA",
            rationale="Short abbreviation",
            evidence_reference="",  # Empty evidence reference is forbidden
        )


# =============================================================================
# 6. Formal Review Approval Workflow & Integrity Gatekeeping
# =============================================================================
def test_formal_review_approval_with_unresolved_blockers(temp_review_store):
    store, _ = temp_review_store
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")
    admin = UserAccount(username="boss", role=UserRole.ADMINISTRATOR, password_hash="h", salt="s")

    # Non-reviewer cannot record decisions
    with pytest.raises(PermissionError, match="Only a Reviewer or Administrator"):
        store.record_decision(
            record_type=RecordType.DATASET,
            record_id="GSE999999",
            reviewer=researcher,
            decision=ReviewStatus.APPROVED,
            justification="Looks good to me",
        )

    # Empty justification rejected
    with pytest.raises(ValueError, match="formal scientific justification"):
        store.record_decision(
            record_type=RecordType.DATASET,
            record_id="GSE999999",
            reviewer=reviewer,
            decision=ReviewStatus.APPROVED,
            justification="",
        )

    # Add open blocking issue
    store.add_comment(
        record_type=RecordType.DATASET,
        record_id="GSE999999",
        author=researcher,
        comment_text="Sample GSM123 has ambiguous condition.",
        is_blocking=True,
    )

    # Reviewer attempting to approve with open blocker is BLOCKED
    with pytest.raises(ValueError, match="Cannot APPROVE record.*open blocking comment"):
        store.record_decision(
            record_type=RecordType.DATASET,
            record_id="GSE999999",
            reviewer=reviewer,
            decision=ReviewStatus.APPROVED,
            justification="Peer review finished.",
        )

    # Resolve comment
    cmts = store.get_comments(RecordType.DATASET, "GSE999999")
    store.resolve_comment(RecordType.DATASET, "GSE999999", cmts[0].comment_id, resolver=reviewer)

    # Now approval succeeds
    decision = store.record_decision(
        record_type=RecordType.DATASET,
        record_id="GSE999999",
        reviewer=reviewer,
        decision=ReviewStatus.APPROVED,
        justification="All replicate assignments and condition mappings verified against supplementary table 1.",
    )
    assert decision.decision == ReviewStatus.APPROVED
    assert store.is_dataset_approved_for_processing("GSE999999") is True


# =============================================================================
# 7. Immutable Audit Trail Tests
# =============================================================================
def test_immutable_audit_trail_logging(temp_review_store):
    store, tmpdir = temp_review_store
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")

    store.add_comment(
        record_type=RecordType.DATASET,
        record_id="GSE232218",
        author=reviewer,
        comment_text="Audit log verification comment.",
    )

    events = store.get_audit_trail(record_type=RecordType.DATASET, record_id="GSE232218")
    assert len(events) >= 1
    ev = events[-1]
    assert ev.event_type == "COMMENT_ADDED"
    assert ev.actor_username == "dr_bob"
    assert ev.record_id == "GSE232218"

    # Verify audit file is physically on disk as JSONL
    audit_file = tmpdir / "review_audit_log.jsonl"
    assert audit_file.exists()
    lines = audit_file.read_text(encoding="utf-8").strip().split("\n")
    assert len(lines) >= 1
    d = json.loads(lines[-1])
    assert d["actor_username"] == "dr_bob"


# =============================================================================
# 8. Multi-Threaded Concurrency Safety
# =============================================================================
def test_multithreaded_concurrency(temp_review_store):
    store, _ = temp_review_store
    num_threads = 8
    comments_per_thread = 10

    def worker(worker_id: int):
        user = UserAccount(
            username=f"worker_{worker_id}",
            role=UserRole.RESEARCHER,
            password_hash="h",
            salt="s",
        )
        for i in range(comments_per_thread):
            store.add_comment(
                record_type=RecordType.DATASET,
                record_id="GSE_CONCURRENT",
                author=user,
                comment_text=f"Concurrent comment from worker {worker_id} iteration {i}",
                is_blocking=False,
            )

    with ThreadPoolExecutor(max_workers=num_threads) as executor:
        futures = [executor.submit(worker, i) for i in range(num_threads)]
        for f in futures:
            f.result()

    comments = store.get_comments(RecordType.DATASET, "GSE_CONCURRENT")
    assert len(comments) == num_threads * comments_per_thread

    summary = store.get_record_summary(RecordType.DATASET, "GSE_CONCURRENT")
    assert summary.total_comments == num_threads * comments_per_thread


# =============================================================================
# 9. GSM-Level Review and Sample Traceability
# =============================================================================
def test_gsm_level_reviews(temp_review_store):
    store, _ = temp_review_store
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")

    # Add comment on a specific GSM sample
    gsm_cmt = store.add_comment(
        record_type=RecordType.GSM_SAMPLE,
        record_id="GSM7068218",
        author=researcher,
        comment_text="Verified as day 35 vehicle control (0.1% DMSO).",
        is_blocking=False,
    )
    assert gsm_cmt.record_type == RecordType.GSM_SAMPLE
    assert gsm_cmt.record_id == "GSM7068218"

    # Propose correction on GSM sample
    gsm_corr = store.propose_correction(
        record_type=RecordType.GSM_SAMPLE,
        record_id="GSM7068218",
        author=researcher,
        field_name="cell_type",
        original_value="Neural progenitor",
        proposed_value="Cortical organoid",
        rationale="Source GEO characteristics label specifies cortical organoid.",
        evidence_reference="GEO:GSM7068218 sample characteristics table",
    )
    assert gsm_corr.field_name == "cell_type"

    # Reviewer accepts GSM correction
    store.decide_correction(
        record_type=RecordType.GSM_SAMPLE,
        record_id="GSM7068218",
        correction_id=gsm_corr.correction_id,
        reviewer=reviewer,
        accept=True,
    )

    gsm_summary = store.get_record_summary(RecordType.GSM_SAMPLE, "GSM7068218")
    assert gsm_summary.accepted_corrections == 1
    assert gsm_summary.pending_corrections == 0


# =============================================================================
# 10. Admin Override and Dataset Rejection Tests
# =============================================================================
def test_admin_force_approval_and_rejection(temp_review_store):
    store, _ = temp_review_store
    admin = UserAccount(username="admin_lead", role=UserRole.ADMINISTRATOR, password_hash="h", salt="s")
    reviewer = UserAccount(username="dr_bob", role=UserRole.REVIEWER, password_hash="h", salt="s")
    researcher = UserAccount(username="alice", role=UserRole.RESEARCHER, password_hash="h", salt="s")

    # Add blocking issue to a new dataset
    store.add_comment(
        record_type=RecordType.DATASET,
        record_id="GSE555555",
        author=researcher,
        comment_text="Unresolved ambiguity.",
        is_blocking=True,
    )

    # Reviewer cannot force approve with open blocker
    with pytest.raises(ValueError, match="Cannot APPROVE record"):
        store.record_decision(
            record_type=RecordType.DATASET,
            record_id="GSE555555",
            reviewer=reviewer,
            decision=ReviewStatus.APPROVED,
            justification="Reviewer trying force approve.",
            force_unresolved=True,
        )

    # Admin CAN force approve with documented justification
    admin_dec = store.record_decision(
        record_type=RecordType.DATASET,
        record_id="GSE555555",
        reviewer=admin,
        decision=ReviewStatus.APPROVED,
        justification="Administrative executive signoff: protocol ambiguity documented and harmless for downstream model.",
        force_unresolved=True,
    )
    assert admin_dec.decision == ReviewStatus.APPROVED
    assert store.is_dataset_approved_for_processing("GSE555555") is True

    # Reviewer records REJECTION
    rej_dec = store.record_decision(
        record_type=RecordType.DATASET,
        record_id="GSE555555",
        reviewer=reviewer,
        decision=ReviewStatus.REJECTED,
        justification="Quality metrics failed post-hoc inspection.",
    )
    assert rej_dec.decision == ReviewStatus.REJECTED
    assert store.is_dataset_approved_for_processing("GSE555555") is False

