#!/bin/bash
# Usage: contrib/d4_starting_points_search_20261211/sync.sh <path> "<commit message>"
# Serialises git across the agent team (shared lock with sibling team), stages only PATH, pushes to main.
set -e
cd /home/user/cd-conjecture
P="$1"; MSG="$2"
exec 9>/tmp/cdgit.lock
flock 9
git add -- "$P"
if ! git diff --cached --quiet; then
  git -c commit.gpgsign=false -c user.name=salpace -c user.email=25727479+salpace@users.noreply.github.com commit -q -m "$MSG" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01Jxjz39v8Wdy8c5GLdw9qdu"
fi
git pull -q --rebase --autostash
git -c push.negotiate=true push -q origin HEAD:main 2>&1 | grep -v "negotiation" || true
git status -sb | head -1
