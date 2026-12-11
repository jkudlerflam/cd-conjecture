#!/bin/bash
# Usage: contrib/d8_chiral_stability_20261211/sync.sh <subdir-or-path> "<commit message>"
# Serialises git operations across the agent team with a file lock; stages only the given path.
set -e
cd /home/user/cd-conjecture
P="$1"; MSG="$2"
exec 9>/tmp/cdgit.lock
flock 9
git add -- "$P"
if ! git diff --cached --quiet; then
  git -c commit.gpgsign=false commit -q -m "$MSG" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01Jxjz3CP6nSG8mxVjmfjoax"
fi
git pull -q --rebase --autostash
git -c push.negotiate=true push -q origin HEAD:main 2>&1 | grep -v "negotiation" || true
git status -sb | head -1
