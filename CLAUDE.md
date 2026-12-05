@AGENTS.md

# Notes for Claude Code

- The project rules are in `AGENTS.md`, imported above. Keep this file short; add rules there.
- Use background subagents for read-only audits and reviews, and background shell commands for runs of minutes.
  A run of hours goes into `tmux` on this machine so that it survives the end of the session; check on it with
  `tmux ls` and by reading its log, not by keeping an agent waiting.
- A scheduled, a running, a finished and a validated run are four different states. Report which one applies.
