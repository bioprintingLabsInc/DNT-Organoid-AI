"""Authentication and role-based access control for research team collaboration (Phase C).

Enforces:
- PBKDF2-HMAC-SHA256 password hashing with cryptographic salt (100,000 iterations).
- No plaintext credentials stored or transmitted.
- Storage path isolated and gitignored (outside version control).
- Role-based permissions: Administrator, Reviewer, Researcher.
- Explicit credentials verification (never allows dropdown spoofing of identity).
"""

from collections.abc import Sequence
from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import secrets
from typing import Any

from src.collaboration.models import UserAccount, UserRole

logger = logging.getLogger(__name__)


def hash_password(password: str, salt: str | None = None) -> tuple[str, str]:
    """Compute PBKDF2-HMAC-SHA256 password hash and salt."""
    if not salt:
        salt = secrets.token_hex(16)
    dk = hashlib.pbkdf2_hmac(
        "sha256",
        password.encode("utf-8"),
        salt.encode("utf-8"),
        iterations=100_000,
    )
    return dk.hex(), salt


def verify_password(password: str, salt: str, expected_hash: str) -> bool:
    """Constant-time verification of password against salt and expected hash."""
    computed_hash, _ = hash_password(password, salt)
    return secrets.compare_digest(computed_hash, expected_hash)


class AuthenticationManager:
    """Manages user authentication, account provisioning, and role-based permissions."""

    # Role permission mappings
    PERMISSIONS = {
        UserRole.ADMINISTRATOR: {
            "can_view": True,
            "can_comment": True,
            "can_propose_corrections": True,
            "can_decide_corrections": True,
            "can_approve": True,
            "can_reject": True,
            "can_manage_users": True,
        },
        UserRole.REVIEWER: {
            "can_view": True,
            "can_comment": True,
            "can_propose_corrections": True,
            "can_decide_corrections": True,
            "can_approve": True,
            "can_reject": True,
            "can_manage_users": False,
        },
        UserRole.RESEARCHER: {
            "can_view": True,
            "can_comment": True,
            "can_propose_corrections": True,
            "can_decide_corrections": False,
            "can_approve": False,
            "can_reject": False,
            "can_manage_users": False,
        },
    }

    def __init__(self, storage_path: Path | str | None = None):
        """Initialize authentication manager with a secure credentials file path."""
        if storage_path is not None:
            self.storage_path = Path(storage_path)
        else:
            env_path = os.environ.get("DNT_USERS_FILE")
            if env_path:
                self.storage_path = Path(env_path)
            else:
                self.storage_path = Path("data/collaboration/users.json")

        self._users: dict[str, UserAccount] = {}
        self._load_users()

    def _load_users(self) -> None:
        """Load user accounts from disk and optional DNT_AUTH_USERS_JSON env."""
        if self.storage_path.exists():
            try:
                with open(self.storage_path, "r", encoding="utf-8") as f:
                    data = json.load(f)
                    for item in data.get("users", []):
                        acc = UserAccount.from_dict(item)
                        self._users[acc.username] = acc
            except Exception as exc:
                logger.error(f"Failed to load users from {self.storage_path}: {exc}")

        env_users_json = os.environ.get("DNT_AUTH_USERS_JSON")
        if env_users_json:
            try:
                parsed = json.loads(env_users_json)
                self.load_users_from_mapping(parsed)
            except Exception as exc:
                logger.error(f"Failed to parse DNT_AUTH_USERS_JSON: {exc}")

    def load_users_from_mapping(self, mapping: dict[str, dict[str, Any]]) -> None:
        """Load pre-hashed team accounts (e.g. from Streamlit st.secrets['auth_users'])."""
        now_str = datetime.now(timezone.utc).isoformat()
        for uname, cfg in mapping.items():
            if not isinstance(cfg, dict) or not cfg.get("password_hash") or not cfg.get("salt"):
                continue
            role_val = cfg.get("role", "reviewer")
            role_enum = UserRole(role_val) if isinstance(role_val, str) else role_val
            acc = UserAccount(
                username=str(uname).strip(),
                role=role_enum,
                password_hash=str(cfg["password_hash"]),
                salt=str(cfg["salt"]),
                email=str(cfg.get("email", "")),
                created_at_utc=str(cfg.get("created_at_utc", now_str)),
                is_active=bool(cfg.get("is_active", True)),
            )
            self._users[acc.username] = acc

    def _save_users(self) -> None:
        """Save user accounts securely to disk."""
        self.storage_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "version": "1.0",
            "last_updated_utc": datetime.now(timezone.utc).isoformat(),
            "users": [acc.to_dict() for acc in self._users.values()],
        }
        temp_path = self.storage_path.with_suffix(".tmp")
        with open(temp_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2)
        temp_path.replace(self.storage_path)

    def authenticate(self, username: str, password: str) -> UserAccount | None:
        """Authenticate a user using username and password.

        Returns UserAccount if valid and active, else None.
        """
        uname = username.strip()
        user = self._users.get(uname)
        if not user or not user.is_active:
            return None
        if verify_password(password, user.salt, user.password_hash):
            return user
        return None

    def create_user(
        self,
        creator: UserAccount | None,
        username: str,
        password: str,
        role: UserRole | str,
        email: str = "",
    ) -> UserAccount:
        """Provision a new user account.

        Requires administrator role unless this is the very first account being bootstrapped.
        """
        uname = username.strip()
        if not uname:
            raise ValueError("Username cannot be empty.")
        if uname in self._users:
            raise ValueError(f"User '{uname}' already exists.")
        if len(password) < 8:
            raise ValueError("Password must be at least 8 characters long.")

        # Check permissions: if users already exist, creator must be administrator
        if self._users and (creator is None or creator.role != UserRole.ADMINISTRATOR):
            raise PermissionError("Only an administrator can create user accounts.")

        role_enum = UserRole(role) if isinstance(role, str) else role
        p_hash, salt = hash_password(password)
        now_str = datetime.now(timezone.utc).isoformat()

        account = UserAccount(
            username=uname,
            role=role_enum,
            password_hash=p_hash,
            salt=salt,
            email=email.strip(),
            created_at_utc=now_str,
            is_active=True,
        )
        self._users[uname] = account
        self._save_users()
        return account

    def get_user(self, username: str) -> UserAccount | None:
        """Retrieve user by username."""
        return self._users.get(username.strip())

    def list_users(self) -> list[UserAccount]:
        """List all registered user accounts."""
        return list(self._users.values())

    def has_permission(self, user: UserAccount, action: str) -> bool:
        """Verify whether a user possesses permission for a given action."""
        if not user.is_active:
            return False
        perms = self.PERMISSIONS.get(user.role, {})
        return perms.get(action, False)

    def check_permission(self, user: UserAccount, action: str) -> bool:
        """Verify whether a user possesses permission for a given action (alias for has_permission)."""
        return self.has_permission(user, action)

    def provision_user(
        self,
        username: str,
        password: str,
        role: UserRole | str,
        email: str = "",
        creator: UserAccount | None = None,
    ) -> UserAccount:
        """Convenience method to provision a user account."""
        return self.create_user(
            creator=creator,
            username=username,
            password=password,
            role=role,
            email=email,
        )
