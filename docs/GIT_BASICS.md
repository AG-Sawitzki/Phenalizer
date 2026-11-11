# Git in plain words

| Word | What it means |
|---|---|
| Repository | A folder that remembers every saved version of its files. |
| Commit | One saved version, with a note saying what changed. |
| Staging (`git add`) | Ticking which changed files go into the next commit. |
| Push | Upload your commits to GitHub. |
| Pull | Download commits that are on GitHub but not yet on this machine. |
| Clone | The first full download of a repository to a new machine. |
| Branch | A side track for trying things without touching the working version. |
| Fork | Your own copy of someone else's repository on GitHub. Not needed here. |
| Pull request | Asking the owner of a repository to take your changes in. Not needed while you work on `main` with write access. |

GitHub is the hub. WSL and the HPC each hold a clone. Code travels only through GitHub.

## The daily routine

Before you start working, on whichever machine you sit at:

```bash
cd <path to>/Phenalizer
git pull
```

When you have changed something and it works:

```bash
git status                 # what changed?
git add -A                 # stage everything that changed
git commit -m "Short note: what and why"
git push
```

Then on the other machine: `git pull`.

## When something looks wrong

| Situation | What to do |
|---|---|
| `git pull` refuses because of local changes | Commit your changes first (add, commit), then pull again. |
| "CONFLICT" after a pull | The same lines were changed on both machines. Stop and ask before continuing; nothing is lost. |
| A file should never be in git (data, a model) | Add its name or folder to `.gitignore`. |
| You want to see what you changed | `git diff` (not yet staged) or `git diff --staged`. |
| You want to throw away changes to one file | `git restore <file>`. This cannot be undone. |
| You want the history | `git log --oneline -15`. |

Tip: always pull before you start and push when you stop. Most conflicts come from
editing the same notebook on both machines without doing that.

## Notebooks and git

Notebook outputs (plots, tables) are not stored in git. A filter removes them at commit
time; the file in your folder keeps its outputs. Run `bash tools/setup_git_filter.sh` once
in every clone to switch the filter on.
