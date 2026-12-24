<div align="center">

# 6D Manifold & Exact Wheel-Locked Prime Navigator

**Windows GUI for prime & Mersenne candidate exploration with dynamic Zeta harmonics, Wheel-harmonic coupling (`W ↔ N`), isolated verification, and real-time visualization.**

</div>

---

## Overview

`prime_6d_manifold_navigator_gfx_3.py` is a Windows desktop utility (Tkinter) designed to explore prime and Mersenne candidates (`2^q - 1`) without hardcoding finite Riemann zeta zero tables.

### Key Highlights

* **Exact `W ↔ N` Coupling:** Locks coprime Wheel cycles (`6`, `30`, `210`, `2310`, …) with dynamically generated Zeta harmonics (`N`).
* **100% Dynamic Zeta Stream:** Generates zero heights on demand via Riemann–von Mangoldt inversion and Hardy `Z(t)` sign refinement.
* **Search / Verification Separation:** Search focuses on 6D projection, Wheel filtering, and small-factor pre-checks; full verification runs in an isolated `spawn` subprocess (`Lucas–Lehmer` / `Miller–Rabin`) so the GUI stays responsive.
* **Huge Exponent Support:** Handles large exponents without materializing `(1 << q) - 1` during search.
* **Checkpoints & Resume:** Supports resuming both search (`prime_search_checkpoint.json`) and verification (`verify_checkpoint.json`).
* **Exports:** Generates `worktodo.txt` (Prime95), `openpfgw_candidates.pfgw`, `CSV`, and `JSON` outputs.
* **Real-Time Visualizer:** Pop-out `Canvas` window displaying the Wheel phase ring, 6D harmonic wavefield, and auto-detected graphics backend metadata.
* **Bilingual UI:** Switch between **English** and **Tiếng Việt**.

---

## Requirements & Setup

* **OS:** Windows (64-bit recommended)
* **Python:** Python 3.10+ (`tkinter` included)
* **Optional acceleration:** `gmpy2` for faster modular/FFT arithmetic during Lucas–Lehmer verification

Run directly:

```powershell
python prime_6d_manifold_navigator_gfx_3.py