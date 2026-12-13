#!/bin/bash
#
# Environment for the VETO-only test-stand MC.
#
#   source env.sh
#
# ratpac finds experiment tables under $RATSHARE/ratdb/<experiment>, and
# RATSHARE is a single directory. Rather than symlink ratdb/VETO_ONLY into the
# installed share tree, this builds a private share directory: every entry of
# the real one is symlinked straight through, and ratdb/VETO_ONLY points here.
# Nothing outside this repository is modified.
#
# Needs a ratpac-two built from the cpnr/ratpac-two RENE branch: the Type A
# light guides use its "genpoly" solid. Point RATPAC_INSTALL at the directory
# holding bin/ratpac.sh if it is not the default below.

RATPAC_INSTALL="${RATPAC_INSTALL:-$HOME/work/with_claude/ratpac-two/install}"

if [ ! -f "$RATPAC_INSTALL/bin/ratpac.sh" ]; then
  echo "env.sh: no ratpac install at $RATPAC_INSTALL" >&2
  echo "        set RATPAC_INSTALL to the directory holding bin/ratpac.sh" >&2
  return 1 2>/dev/null || exit 1
fi

source "$RATPAC_INSTALL/bin/ratpac.sh"

_here="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" && pwd)"
_real="$RATSHARE"
_over="$_here/.ratshare"

# Built once and then reused. Parallel jobs may source this at the same moment,
# so the overlay is assembled under a unique name and moved into place: mv onto
# an existing directory fails, and the loser just discards its copy.
if [ "$(readlink "$_over/ratdb/VETO_ONLY" 2>/dev/null)" != "$_here/ratdb/VETO_ONLY" ]; then
  _tmp="$_over.$$.tmp"
  rm -rf "$_tmp"
  mkdir -p "$_tmp/ratdb"
  for _e in "$_real"/*; do
    [ "$(basename "$_e")" = "ratdb" ] && continue
    ln -s "$_e" "$_tmp/$(basename "$_e")"
  done
  for _e in "$_real"/ratdb/*; do
    [ "$(basename "$_e")" = "VETO_ONLY" ] && continue
    ln -s "$_e" "$_tmp/ratdb/$(basename "$_e")"
  done
  ln -s "$_here/ratdb/VETO_ONLY" "$_tmp/ratdb/VETO_ONLY"
  if ! mv "$_tmp" "$_over" 2>/dev/null; then
    rm -rf "$_tmp"
  fi
fi

# Force a rebuild after reinstalling or upgrading ratpac:  rm -rf .ratshare

export RATSHARE="$_over"
export PYTHONPATH="$RATSHARE/python:$PYTHONPATH"

echo "VETO_only_MC: $_here"
echo "ratpac:       $RATROOT"
echo "tables:       $(readlink "$_over/ratdb/VETO_ONLY")"

unset _here _real _over _e _tmp
