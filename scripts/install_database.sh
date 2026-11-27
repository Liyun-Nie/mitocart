#!/usr/bin/env bash
# Install the MitoCart reference database into a shared directory and
# create a checkout-root symlink named database/.
#
# Usage:
#   bash scripts/install_database.sh
#   bash scripts/install_database.sh --archive /path/to/mitocart-db-2026.10.tar.gz
#   bash scripts/install_database.sh --version 2026.10 --prefix "$HOME/.local/share/mitocart/database"
set -euo pipefail

DBVER_DEFAULT="2026.10"
TOOL_VERSION="0.9.0"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECKOUT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
DBVER="$DBVER_DEFAULT"
ARCHIVE=""
URL=""
PREFIX="${MITOCART_DATABASE_DIR:-$HOME/.local/share/mitocart/database}"
URL_SET=0

usage() {
  cat <<EOF
Usage: bash scripts/install_database.sh [options]

Install the immutable MitoCart reference database and link it as ./database
in this checkout.

Options:
  --version VER     Database version (default: ${DBVER_DEFAULT})
  --archive FILE    Local mitocart-db-<VER>.tar.gz (offline install)
  --url URL         Download URL (default: GitHub Release v${TOOL_VERSION})
  --prefix DIR      Parent install directory (default:
                    \${MITOCART_DATABASE_DIR:- \$HOME/.local/share/mitocart/database})
  -h, --help        Show this help and exit 0
EOF
}

die() {
  echo "ERROR: $*" >&2
  exit 1
}

log() {
  echo "[install_database] $*"
}

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "required command not found: $1"
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --version)
      [[ $# -ge 2 ]] || die "--version requires a value"
      DBVER="$2"
      shift 2
      ;;
    --archive)
      [[ $# -ge 2 ]] || die "--archive requires a value"
      ARCHIVE="$2"
      shift 2
      ;;
    --url)
      [[ $# -ge 2 ]] || die "--url requires a value"
      URL="$2"
      URL_SET=1
      shift 2
      ;;
    --prefix)
      [[ $# -ge 2 ]] || die "--prefix requires a value"
      PREFIX="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      die "unknown argument: $1"
      ;;
  esac
done

if [[ -z "$URL" ]]; then
  URL="https://github.com/Liyun-Nie/mitocart/releases/download/v${TOOL_VERSION}/mitocart-db-${DBVER}.tar.gz"
fi

need_cmd tar
need_cmd sha256sum
need_cmd mkdir
need_cmd mv
need_cmd ln
need_cmd mktemp

ARCHIVE_SHA_FILE="${SCRIPT_DIR}/database.archive.sha256"
FILES_SHA_FILE="${SCRIPT_DIR}/database.files.sha256"
[[ -f "$ARCHIVE_SHA_FILE" ]] || die "missing ${ARCHIVE_SHA_FILE}"
[[ -f "$FILES_SHA_FILE" ]] || die "missing ${FILES_SHA_FILE}"

EXPECTED_ARCHIVE_SHA="$(awk 'NF {print $1; exit}' "$ARCHIVE_SHA_FILE")"
[[ -n "$EXPECTED_ARCHIVE_SHA" && ${#EXPECTED_ARCHIVE_SHA} -eq 64 ]] || \
  die "could not read a SHA-256 from ${ARCHIVE_SHA_FILE}"

INSTALL_DIR="${PREFIX}/${DBVER}"
LINK_PATH="${CHECKOUT_ROOT}/database"

verify_tree() {
  local root="$1"
  [[ -d "$root" ]] || return 1
  (cd "$root" && sha256sum -c "$FILES_SHA_FILE" --quiet)
}

link_checkout() {
  if [[ -L "$LINK_PATH" ]]; then
    ln -sfn "$INSTALL_DIR" "$LINK_PATH"
    log "updated symlink ${LINK_PATH} -> ${INSTALL_DIR}"
    return 0
  fi
  if [[ -e "$LINK_PATH" ]]; then
    die "refusing to overwrite existing directory ${LINK_PATH}; move it aside or install into a clean checkout"
  fi
  ln -s "$INSTALL_DIR" "$LINK_PATH"
  log "created symlink ${LINK_PATH} -> ${INSTALL_DIR}"
}

if [[ -d "$INSTALL_DIR" ]] && verify_tree "$INSTALL_DIR"; then
  log "database ${DBVER} already installed at ${INSTALL_DIR} (checksums OK); skipping download"
  link_checkout
  exit 0
fi

if [[ -n "$ARCHIVE" ]]; then
  [[ -f "$ARCHIVE" ]] || die "archive not found: ${ARCHIVE}"
  SRC="$ARCHIVE"
else
  need_cmd curl
  if [[ "$URL_SET" -eq 0 && -n "${MITOCART_DB_URL:-}" ]]; then
    URL="$MITOCART_DB_URL"
  fi
  tmpdir="$(mktemp -d)"
  trap 'rm -rf "$tmpdir"' EXIT
  SRC="${tmpdir}/mitocart-db-${DBVER}.tar.gz"
  log "downloading ${URL}"
  curl -L --fail -C - -o "$SRC" "$URL"
fi

got="$(sha256sum "$SRC" | awk '{print $1}')"
if [[ "$got" != "$EXPECTED_ARCHIVE_SHA" ]]; then
  die "archive SHA-256 mismatch: got ${got}, expected ${EXPECTED_ARCHIVE_SHA}"
fi

stage="$(mktemp -d)"
trap 'rm -rf "$stage" ${tmpdir:-}' EXIT
mkdir -p "$stage/db"
tar -C "$stage/db" -xzf "$SRC"
verify_tree "$stage/db" || die "extracted files failed per-file SHA-256 check"
mkdir -p "$PREFIX"
if [[ -d "$INSTALL_DIR" ]]; then
  rm -rf "${INSTALL_DIR}.stale.$$"
  mv "$INSTALL_DIR" "${INSTALL_DIR}.stale.$$"
fi
mv "$stage/db" "$INSTALL_DIR"
rm -rf "${INSTALL_DIR}.stale.$$" 2>/dev/null || true
log "installed database ${DBVER} at ${INSTALL_DIR}"
link_checkout
echo "OK ${INSTALL_DIR}"
