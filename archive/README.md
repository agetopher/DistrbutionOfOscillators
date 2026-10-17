# Archive

Not maintained. Everything here is the pre-rewrite code (experiments, the flat `src/` modules, `src/campaign/`, and their tests).
It runs as it was at git tag `pre-rewrite` (commit c30b47e): `git checkout pre-rewrite`, then use the commands in that
tree's README/CLAUDE.md. Inside `archive/` the code is kept only as a reference: `archive/data` is a symlink to `../data`
so that `archive/src/network.py` still loads, and `tests/test_equivalence.py` imports `archive/src/campaign` as the old
reference implementation. Archived tests are not part of the default `pytest` run (`pytest.ini` points at `tests/`).
`xppaut/generate_*.py` import the old `src/` modules and now need `archive/src` on `PYTHONPATH` (or the tag).
