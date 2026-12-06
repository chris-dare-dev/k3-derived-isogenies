# k3-derived-isogenies

The notes, code and stored data behind a negative result: a class-group action on ordinary K3 surfaces gives no new hard problem for cryptography. [README.md](README.md) states the result and [GUIDE.md](GUIDE.md) is the full reference.

## Layout

GUIDE.md's "Repository layout" table says what each path holds. The root holds four folders, and `.github/check_root.py` keeps it to them and the files it lists:

| Folder | Holds |
| --- | --- |
| `src/` | The code: the registry of computations (`k3tasks`), the scheduler (`taskbatch`), its runner (`runners`), and the bookkeeping that adopts records and writes the claim tables (`bookkeeping`) |
| `tests/` | Tests of that code, standard library only |
| `data/` | What the repository publishes: batch files, records, the claim registry |
| `research/` | The research trail: the numbered notes, the scripts behind them, the notebooks |

Each new file goes in one of these places:

| New file | Place |
| --- | --- |
| A note | `research/docs/NN-<slug>.md`, numbered after the last one, with its row in `research/docs/README.md` |
| A script behind a note | `research/experiments/` |
| A batch file | `data/batches/` |
| A record | `data/records/`, written by `make record` from a finished run |
| A claim | `data/claims/claims.toml`; `make tables` rewrites the generated tables |
| Scheduler, registry or bookkeeping code | its package under `src/`, with a test in `tests/` |

A new root entry needs the owner's agreement and its reason beside it in `.github/check_root.py`.
