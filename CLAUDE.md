# Claude Code notes

Follow **`AGENTS.md` exactly**. It is the shared contract for Grok Build, Claude Code, and humans. `SPEC.md` is the numerical and API source of truth.

## Claude Code specifics

- Read `AGENTS.md` and `SPEC.md` before editing DSP, tests, or CI.
- This is a C++20/C99 library, not a web app. Do not scaffold a frontend or publish a site.
- Keep the streaming core header-only under `include/biodsp/`. The C ABI lives in `include/biodsp/biodsp_c.h` and `src/biodsp_c.cpp`.
- After C++ changes, run the Release build, unit tests, ASan+UBSan tests, and `tests/validate_scipy.py` as listed in `AGENTS.md`.
- Do not introduce `new` / `std::vector` growth / exceptions on `process()`, `push()`, or `update()`.
- Prefer small, reviewable diffs. If filter math changes, update `SPEC.md` and the SciPy validator in the same change.
