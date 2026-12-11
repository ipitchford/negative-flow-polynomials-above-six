# Replay receipt (release 0.1.0-candidate)

Fresh copy of the frozen candidate, run from `code/` on 2026-12-11T12:52:59Z (ended 2026-12-11T12:56:00Z):

    PYTHON=<CPython 3.12> bash reproduce.sh quick

- Interpreter: CPython 3.12.11 (Homebrew), standard library only, one thread, macOS (arm64).
- Result: exit 0, ends `ALL quick CHECKS PASSED`. Identical to the recorded files: `evidence/small.log`, `evidence/brute_transfer.txt`, `evidence/comparison.txt`, `evidence/petersen_16_6.txt`; both CRT verifications printed `EXACT EQUALITY PROVED`. The package files were unchanged by the run.
- Negative control: a residue in a copy of `evidence/crt601.txt` was changed by one; `crt_verify.py` then exited non-zero.
- `compare.py` and `verify_small_flow.py` use `assert`; `reproduce.sh` unsets `PYTHONOPTIMIZE` and invokes the interpreter without `-O`, so the runner always executes them with assertions on.
- Not rerun at release: `bash reproduce.sh full` (C++ certificate computations and multi-modular recomputation; about 90 minutes, needs GMP and OpenMP). The lead ran the five certificate computations once in a clean copy on 11 December 2026, byte-identical to `evidence/` (see VERIFICATION.md).
- After the replay only the DOI line on the title page of manuscript.tex, the rebuilt manuscript.pdf, the DOI paragraph in README.md, AI_INDEX.md, SHA256SUMS and these release records changed; no code or recorded output changed.
- GitHub CI (Linux, CPython 3.12) runs `sha256sum -c SHA256SUMS` and `bash reproduce.sh quick` on every push.
