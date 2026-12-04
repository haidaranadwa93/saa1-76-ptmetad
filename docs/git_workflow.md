# Git workflow for this project

## 1. First upload (once, on your computer)

```bash
git config --global user.name "Haidara Nadwa"        # name shown on your commits
git config --global user.email "you@example.org"     # use the email of your GitHub account
cd ~/projects                                         # the parent folder
unzip saa1-76-ptmetad.zip                             # the repository folder
cd saa1-76-ptmetad                                    # go inside it
git init                                              # start version control here
git branch -M main                                    # call the main branch "main"
git status                                            # list the files git sees
git add .                                             # stage everything not in .gitignore
git status                                            # check: no .xtc .cpt .tpr .edr COLVAR HILLS
git commit -m "SAA1-76 HLDA + PT-MetaD workflow"      # first snapshot
```

On github.com: **New repository** → name `saa1-76-ptmetad` → no README, no
.gitignore, no license (you already have them) → **Create**. Then:

```bash
git remote add origin https://github.com/<you>/saa1-76-ptmetad.git   # link to GitHub
git push -u origin main                                               # upload; -u remembers the link
```

GitHub asks for a password: use a personal access token (Settings →
Developer settings → Personal access tokens), or set up an SSH key once.

## 2. Use it on Leonardo

```bash
cd $HOME
git clone https://github.com/<you>/saa1-76-ptmetad.git    # copy of the repository
cd saa1-76-ptmetad
git pull                                                  # later: get the newest version
```

Edit code on one machine at a time. If you change something on Leonardo,
`git add`, `git commit`, `git push` there, and `git pull` on your computer.

## 3. Everyday cycle

```bash
git pull                                   # start from the latest version
# ...edit files...
git status                                 # what changed
git diff                                   # the exact changes
git add scripts/04_fes.py                  # stage the files of one change
git commit -m "FES: add Rg profile"        # one commit per change, message says what
git push                                   # upload
```

## 4. Try something without breaking the working version

```bash
git switch -c try/center-bins              # new branch for the experiment
# ...edit, add, commit...
git switch main                            # back to the working version
git merge try/center-bins                  # keep the experiment
git branch -d try/center-bins              # delete the finished branch
```

## 5. Mistakes

```bash
git restore scripts/04_fes.py              # undo uncommitted edits in a file
git rm --cached big_file.xtc               # stop tracking a file added by mistake (file stays on disk)
git commit -m "Remove big_file.xtc"        # record that
git log --oneline                          # list commits
```

If a large file was already pushed, ask for help before going further:
it has to be removed from the history, not only from the last commit.

## 6. Release with a DOI

1. On zenodo.org, log in with GitHub → **GitHub** → switch on this repository.
2. Then:

```bash
git tag -a v1.0.0 -m "Code as used in JPCL 2025, 16, 13190"   # mark this version
git push origin v1.0.0                                         # upload the tag
```

3. On GitHub: **Releases** → **Draft a new release** → choose `v1.0.0` → **Publish**.
   Zenodo archives it and gives a DOI; add the DOI badge to the README.
