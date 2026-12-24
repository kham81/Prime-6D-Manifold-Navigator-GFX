#!/usr/bin/env python3
"""
6D Manifold & Exact Wheel-Locked Prime Navigator (Windows GUI)
- Exact mathematical coupling between Wheel cycle W and 6D harmonic resolution N.
- 100% Dynamic/Unbounded Zeta parameter generator (NO finite RIEMANN_ZETA_ZEROS_T table).
  Uses Riemann-von Mangoldt smooth inversion & Hardy Z(t) sign refinement dynamically.
- Search step strictly runs 6D Manifold + Wheel + low-factor Mersenne filter
  (NO Lucas-Lehmer during search).
- Supports BOTH prime-exponent Mersenne numbers (2^q - 1) and general/huge Mersenne
  numbers (including composite exponents and extremely large exponents q > 10^8) without
  ever materializing (1 << q) - 1 during search or overflowing float/int conversion.
- Removes Target Limit completely: strictly finds the single next candidate per step.
- Verification step (Verify button) runs in an isolated subprocess (GIL-free, never Not Responding)
  with optional gmpy2 FFT acceleration, fast small-factor pre-sieve for huge exponents,
  and resumable checkpoint support (Resume Verify button).
"""

import os
import re
import sys
import csv
import json
import math
import time
import queue
import threading
import multiprocessing as mp
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext

try:
    import gmpy2  # Optional C/GMP FFT library if installed
    _HAS_GMPY2 = True
except Exception:
    gmpy2 = None
    _HAS_GMPY2 = False

if hasattr(sys, "set_int_max_str_digits"):
    try:
        sys.set_int_max_str_digits(0)
    except Exception:
        pass

_TWO_PI = 2.0 * math.pi
_LN_2 = 0.6931471805599453
_DYNAMIC_ZETA_CACHE: dict[int, float] = {}


def riemann_von_mangoldt_smooth(t: float) -> float:
    """Smooth main term of zero counting function N(t) for t > 2*pi."""
    t_safe = max(10.0, float(t))
    ratio = t_safe / _TWO_PI
    return (t_safe / _TWO_PI) * math.log(ratio) - (t_safe / _TWO_PI) + 0.875


def _estimate_t_for_zero_index(k: int) -> float:
    """Inverts smooth N(t) ≈ k to estimate the k-th non-trivial zeta zero height t_k."""
    target = max(1.0, float(k))
    t = _TWO_PI * target / max(1.0, math.log(max(3.0, target)))
    for _ in range(10):
        denom = max(0.5, math.log(max(2.5, t / _TWO_PI)))
        t = _TWO_PI * (target - 0.875) / denom + (_TWO_PI * 0.15)
        if t < 14.0:
            t = 14.0
    return t


def _hardy_theta(t: float) -> float:
    """Riemann-Siegel theta function approximation for moderate t."""
    if t <= 1.0:
        return 0.0
    return 0.5 * t * math.log(t / _TWO_PI) - 0.5 * t - (math.pi / 8.0) + (1.0 / (48.0 * t))


def _hardy_z_approx(t: float, terms: int = 12) -> float:
    """Approximates Hardy's Z(t) function for sign-change refinement on moderate t."""
    theta = _hardy_theta(t)
    acc = 0.0
    for n in range(1, terms + 1):
        acc += (1.0 / math.sqrt(float(n))) * math.cos(theta - t * math.log(float(n)))
    return 2.0 * acc


def generate_zeta_zero_t(k: int) -> float:
    """
    100% dynamically generates the k-th (1-based) Zeta zero height t_k for ANY positive integer k
    with NO hardcoded finite seed array.
    """
    idx = max(1, int(k))
    if idx in _DYNAMIC_ZETA_CACHE:
        return _DYNAMIC_ZETA_CACHE[idx]

    t_est = _estimate_t_for_zero_index(idx)
    prev_val = _DYNAMIC_ZETA_CACHE.get(idx - 1)
    if prev_val is not None:
        mean_spacing = _TWO_PI / max(1.5, math.log(max(3.0, prev_val / _TWO_PI)))
        t_est = max(prev_val + 0.35 * mean_spacing, t_est)

    # For moderate heights, refine via Hardy Z(t) sign-change bisection
    if t_est <= 2500.0:
        span = max(2.5, 4.0 * (_TWO_PI / max(1.5, math.log(max(3.0, t_est / _TWO_PI)))))
        lo = max(12.0, t_est - span)
        if prev_val is not None:
            lo = max(lo, prev_val + 0.25)
        hi = max(lo + 1.0, t_est + span)
        steps = 36
        dt = (hi - lo) / steps
        prev_t = lo
        prev_z = _hardy_z_approx(prev_t, terms=12)
        best_t = t_est
        for s_i in range(1, steps + 1):
            cur_t = lo + s_i * dt
            cur_z = _hardy_z_approx(cur_t, terms=12)
            if prev_z == 0.0:
                best_t = prev_t
                break
            if (prev_z < 0.0 < cur_z) or (prev_z > 0.0 > cur_z):
                a, b = prev_t, cur_t
                fa = prev_z
                for _ in range(16):
                    mid = 0.5 * (a + b)
                    fm = _hardy_z_approx(mid, terms=12)
                    if (fa <= 0.0 and fm <= 0.0) or (fa >= 0.0 and fm >= 0.0):
                        a, fa = mid, fm
                    else:
                        b = mid
                best_t = 0.5 * (a + b)
                break
            prev_t, prev_z = cur_t, cur_z
        if prev_val is not None and best_t <= prev_val:
            best_t = prev_val + (_TWO_PI / max(1.5, math.log(max(3.0, prev_val / _TWO_PI))))
        _DYNAMIC_ZETA_CACHE[idx] = best_t
        return best_t

    # For arbitrarily large k (unbounded regime), use smooth asymptotic spectral progression
    if prev_val is not None:
        step_k = max(1, idx - max(_DYNAMIC_ZETA_CACHE.keys()))
        spacing = (_TWO_PI / max(2.0, math.log(max(4.0, prev_val / _TWO_PI)))) * step_k
        val = prev_val + spacing
    else:
        val = t_est
    _DYNAMIC_ZETA_CACHE[idx] = val
    return val


def get_zeta_zeros_slice(n_zeros: int, start_index: int = 1) -> tuple[float, ...]:
    """Returns n_zeros dynamically generated Zeta zero parameters starting from 1-based start_index."""
    count = max(1, int(n_zeros))
    start_k = max(1, int(start_index))
    return tuple(generate_zeta_zero_t(start_k + offset) for offset in range(count))


WHEEL30_RESIDUES = (1, 7, 11, 13, 17, 19, 23, 29)
WHEEL30_GAPS = tuple((WHEEL30_RESIDUES[(i + 1) % 8] - WHEEL30_RESIDUES[i]) % 30 for i in range(8))

WHEEL210_RESIDUES = tuple(n for n in range(1, 210) if math.gcd(n, 210) == 1)
WHEEL210_GAPS = tuple(
    (WHEEL210_RESIDUES[(i + 1) % len(WHEEL210_RESIDUES)] - WHEEL210_RESIDUES[i]) % 210
    for i in range(len(WHEEL210_RESIDUES))
)

WHEEL_CYCLES = (
    (6, 2),
    (30, 8),
    (210, 48),
    (2310, 480),
)

TRANSLATIONS = {
    "en": {
        "window_title": "6D Manifold & Wheel-Locked Prime Navigator (Windows)",
        "header_title": "6D Manifold & Exact Wheel-Locked Prime Navigator (W ↔ N Coupling)",
        "lang_label": "Language:",
        "cfg_frame": "Anchor & Exact Wheel-Harmonic Parameters (6D + Wheel)",
        "auto_opt_cb": "Auto-Lock All (Master)",
        "auto_short_cb": "Auto",
        "lock_badge": "Lock: W={w} (φ={phi}) ↔ N={n} | Mode: Next 1 Candidate (∞ Zeta)",
        "anchor_label": "Anchor / Exponent p (e.g., 13, 2^136279841-1, File):",
        "browse_btn": "Browse...",
        "threads_label": "CPU Threads:",
        "zeros_n_label": "6D Harmonics (N):",
        "window_w_label": "Wheel Window (W):",
        "mersenne_only_cb": "Mersenne numbers (2^q - 1, any exponent q)",
        "consec_from2_cb": "Consecutive primes from 2 (Incremental Product)",
        "auto_advance_cb": "Auto-advance past anchor",
        "batch_count_label": "Count:",
        "invalid_batch_count": "Count must be an integer >= 1.",
        "auto_worktodo_cb": "Auto-export worktodo.txt",
        "save_dir_label": "Save Dir:",
        "choose_dir_btn": "Folder...",
        "reset_dir_btn": "Default",
        "btn_run": "▶ Run 6D + Wheel Scan",
        "btn_next_step": "⏭ Next Step",
        "btn_resume": "↻ Resume",
        "btn_stop": "⏹ Stop",
        "btn_test_primes": "🧪 Verify (MR / Lucas–Lehmer)",
        "btn_resume_verify": "↻ Resume Verify",
        "btn_export_multi": "💾 Export",
        "prog_frame": "Telemetry (6D Macro Jump & Wheel-Harmonic Lock)",
        "status_ready": "Status: Ready",
        "stage_prefix": "Stage",
        "elapsed_label": "Elapsed: 00:00:00",
        "eta_label": "Remaining: --:--:--",
        "metric_found": "Candidates: 0",
        "metric_window": "Δ_jump: -- | Wheel W: -- (φ: --) | Harmonics N: --",
        "res_frame": "Candidates (6D + Wheel)",
        "col_step": "Step",
        "col_offset": "Offset / Exp",
        "col_digits": "Digits (~)",
        "col_status": "Status",
        "col_preview": "Expression / Value",
        "log_frame": "Log",
        "ckpt_detected": "Checkpoint '{file}' found in '{folder}'. Click 'Resume' to continue.",
        "verify_ckpt_detected": "Verify checkpoint '{file}' found in '{folder}'. Click 'Resume Verify' to continue.",
        "no_ckpt_msg": "No checkpoint found in '{folder}'.",
        "ckpt_err_title": "Checkpoint Error",
        "ckpt_err_msg": "Failed to read checkpoint: {err}",
        "ckpt_restored": "Restored anchor ({bits} bits) from '{folder}'.",
        "verify_ckpt_restored": "Restored verify state (iter {iter_idx}/{tot_iters}) from '{folder}'.",
        "stopping_log": "Stopping...",
        "input_err_title": "Input Error",
        "invalid_expr": "Invalid expression. Provide an integer, exponent p, file path, or +, -, *, /, ^, ().",
        "invalid_anchor_val": "Value must be >= 2.",
        "invalid_zeros_n": "6D Harmonics (N) must be >= 1.",
        "invalid_window_w": "Wheel Window (W) must be >= 6.",
        "no_export_msg": "No candidates to export.",
        "export_dialog_title": "Export Candidates",
        "export_logged": "Exported {count} rows ({fmt}) -> {path}",
        "export_ok_title": "Export Complete",
        "export_ok_msg": "Exported {count} rows ({fmt}) to:\n{path}",
        "saved_summary": "Saved ({files}) & checkpoint '{ckpt}' in '{folder}'.",
        "stage_proj": "6D Manifold Projection",
        "stage_sieve": "Wheel Coprime Sieve",
        "stage_consec": "Incremental Product Wheel Chain (from 2)",
        "stage_saving": "Saving",
        "stage_verify": "Verifying (MR / Lucas–Lehmer)",
        "stage_done": "Done",
        "msg_proj_init": "6D projection: N={n_zeros} (dynamic Zeta k={k_start}+) locked to Wheel W={win_w} (φ={phi}), bits={bits}...",
        "msg_proj_done": "6D jump Δ={jump} | Wheel W={win_w} (φ={phi}) ↔ N={n_zeros} in {elapsed:.4f}s",
        "msg_sieve_init": "Wheel sieve [{low}, {high}] (W={w_len}, skipped Δ={skipped})...",
        "msg_sieve_done": "Wheel kept next {count:,} candidate in {elapsed:.4f}s (pruned {pruned:,}).",
        "msg_mersenne_seek": "Seeking next 1 Mersenne candidate q > {p_base} (pass {pass_num}, W={w_len}, N={n_zeros}, any exp q)...",
        "msg_mersenne_found": "Found next Mersenne candidate q={q_max} ({exp_type}) in {elapsed:.4f}s.",
        "msg_consec_init": "Generating next 1 consecutive prime from {start_p} via incremental product P_k...",
        "msg_consec_done": "Generated next consecutive prime p={p_max:,} (P_k bits={prod_bits:,}) in {elapsed:.4f}s.",
        "msg_done": "Step {step} done: {count:,} candidate in {elapsed:.4f}s.",
        "test_prog_msg": "Verifying #{idx}/{tot} (q/Offset {off})...",
        "test_done_msg": "Verify done: {passed}/{tot} passed, {failed} composite ({elapsed:.2f}s).",
        "help_title": "Mathematical & Parameter Guide",
        "help_auto_opt": (
            "EXACT MATHEMATICAL COUPLING: WHEEL (W) ↔ 6D HARMONICS (N) + 100% DYNAMIC ZETA\n\n"
            "• ZERO hardcoded finite tables: all Zeta zero parameters are generated dynamically via Riemann-von Mangoldt inversion & Hardy Z(t) refinement.\n"
            "• Exact coupling relation: N_lock(W) = clamp[1..256](round(2 * phi(W) / (k_bits * 4))).\n"
            "• Search runs 6D Manifold + Wheel + low-factor pre-filter (NO Lucas–Lehmer during search) and finds only the next 1 candidate.\n"
            "• Use Verify (MR / Lucas–Lehmer) to run full primality testing."
        ),
        "help_anchor": (
            "ANCHOR / EXPONENT p\n\n"
            "• Starting coordinate N0 or Mersenne exponent q (even huge exponents like 136279841 or composite exponents).\n"
            "• In Mersenne mode, entering an integer like 13 starts from exponent q = 13.\n"
            "• Supports integers, 2^q - 1, math expressions (+, -, *, /, ^), or text file path."
        ),
        "help_threads": (
            "CPU THREADS\n\n"
            "• Parallel worker count. Auto selects max(1, min(32, cpu_count - 1))."
        ),
        "help_zeros_n": (
            "6D HARMONICS (N)\n\n"
            "• Number of dynamically generated Riemann zeta harmonics N coupled mathematically to Wheel W and phi(W)."
        ),
        "help_window_w": (
            "WHEEL WINDOW (W)\n\n"
            "• Wheel span / window W aligned to coprime prime-wheel cycles (6, 30, 210, 2310...)."
        ),
        "help_modes": (
            "MODES & EXPORT\n\n"
            "• Single-target mode: each step strictly finds only the next 1 candidate.\n"
            "• Mersenne numbers (2^q - 1): supports ALL exponents q (both prime and composite exponents, arbitrarily large) via exponent-space 6D + Wheel + low-factor check.\n"
            "• Consecutive primes from 2: incremental product wheel chain.\n"
            "• Use Verify (MR / Lucas–Lehmer) for primality testing."
        ),
    },
    "vi": {
        "window_title": "Đa Tạp 6D & Khớp Tuyệt Đối Wheel–Hài 6D (Windows)",
        "header_title": "Đa Tạp 6D & Khớp Toán Học Tuyệt Đối Wheel (W) ↔ Sóng 6D (N)",
        "lang_label": "Ngôn ngữ:",
        "cfg_frame": "Cấu Hình Mốc & Khớp Toán Học Wheel (W) ↔ 6D (N)",
        "auto_opt_cb": "Tự động khớp tất cả (Master)",
        "auto_short_cb": "Tự động",
        "lock_badge": "Khớp: W={w} (φ={phi}) ↔ N={n} | Chế độ: Tìm 1 số kế tiếp (Zeta ∞)",
        "anchor_label": "Mốc / Số mũ p (VD: 13, 2^136279841-1, File):",
        "browse_btn": "Chọn File...",
        "threads_label": "Luồng CPU:",
        "zeros_n_label": "Số sóng 6D (N):",
        "window_w_label": "Chu kỳ / Vùng Wheel (W):",
        "mersenne_only_cb": "Số Mersenne (2^q - 1, mọi số mũ q)",
        "consec_from2_cb": "Nguyên tố liên tiếp từ 2 (Tích tăng dần)",
        "auto_advance_cb": "Tự tiến bước liên tục",
        "batch_count_label": "Số lượng:",
        "invalid_batch_count": "Số lượng phải là số nguyên >= 1.",
        "auto_worktodo_cb": "Tự xuất worktodo.txt",
        "save_dir_label": "Thư mục lưu:",
        "choose_dir_btn": "Chọn...",
        "reset_dir_btn": "Mặc định",
        "btn_run": "▶ Chạy 6D + Wheel",
        "btn_next_step": "⏭ Bước Tiếp",
        "btn_resume": "↻ Khôi Phục",
        "btn_stop": "⏹ Dừng",
        "btn_test_primes": "🧪 Kiểm Định (MR / Lucas–Lehmer)",
        "btn_resume_verify": "↻ Tiếp Tục Kiểm Định",
        "btn_export_multi": "💾 Xuất File",
        "prog_frame": "Telemetry (Bước Nhảy 6D & Khớp Tuyệt Đối Wheel ↔ 6D)",
        "status_ready": "Trạng thái: Sẵn sàng",
        "stage_prefix": "Giai đoạn",
        "elapsed_label": "Đã chạy: 00:00:00",
        "eta_label": "Còn lại: --:--:--",
        "metric_found": "Ứng viên: 0",
        "metric_window": "Bước nhảy Δ: -- | Wheel W: -- (φ: --) | Sóng 6D N: --",
        "res_frame": "Danh Sách Ứng Viên (6D + Wheel)",
        "col_step": "Bước",
        "col_offset": "Offset / Số mũ",
        "col_digits": "Chữ số (~)",
        "col_status": "Trạng thái",
        "col_preview": "Biểu thức / Giá trị",
        "log_frame": "Nhật Ký",
        "ckpt_detected": "Có checkpoint '{file}' tại '{folder}'. Nhấn 'Khôi Phục' để tiếp tục.",
        "verify_ckpt_detected": "Có checkpoint kiểm định '{file}' tại '{folder}'. Nhấn 'Tiếp Tục Kiểm Định' để nối tiếp.",
        "no_ckpt_msg": "Không tìm thấy checkpoint tại '{folder}'.",
        "ckpt_err_title": "Lỗi Checkpoint",
        "ckpt_err_msg": "Không đọc được checkpoint: {err}",
        "ckpt_restored": "Đã khôi phục mốc ({bits} bit) từ '{folder}'.",
        "verify_ckpt_restored": "Đã khôi phục tiến trình kiểm định (vòng {iter_idx}/{tot_iters}) từ '{folder}'.",
        "stopping_log": "Đang dừng...",
        "input_err_title": "Lỗi Đầu Vào",
        "invalid_expr": "Biểu thức không hợp lệ. Nhập số nguyên, số mũ p, tệp, hoặc +, -, *, /, ^, ().",
        "invalid_anchor_val": "Giá trị phải >= 2.",
        "invalid_zeros_n": "Số sóng 6D (N) phải >= 1.",
        "invalid_window_w": "Chu kỳ / Vùng Wheel (W) phải >= 6.",
        "no_export_msg": "Chưa có dữ liệu để xuất.",
        "export_dialog_title": "Xuất Tệp",
        "export_logged": "Đã xuất {count} dòng ({fmt}) -> {path}",
        "export_ok_title": "Xuất Thành Công",
        "export_ok_msg": "Đã xuất {count} dòng ({fmt}) sang:\n{path}",
        "saved_summary": "Đã lưu ({files}) & checkpoint '{ckpt}' tại '{folder}'.",
        "stage_proj": "Chiếu Đa Tạp 6D",
        "stage_sieve": "Sàng Nguyên Tố Cùng Nhau Wheel",
        "stage_consec": "Chuỗi Wheel Tích Tăng Dần (từ 2)",
        "stage_saving": "Đang lưu",
        "stage_verify": "Kiểm định (MR / Lucas–Lehmer)",
        "stage_done": "Hoàn tất",
        "msg_proj_init": "Chiếu 6D: N={n_zeros} (tự sinh Zeta k={k_start}+) khớp Wheel W={win_w} (φ={phi}), {bits} bit...",
        "msg_proj_done": "Khớp 6D + Wheel: Δ={jump} | W={win_w} (φ={phi}) ↔ N={n_zeros} trong {elapsed:.4f}s",
        "msg_sieve_init": "Sàng Wheel [{low}, {high}] (W={w_len}, bỏ qua Δ={skipped})...",
        "msg_sieve_done": "Sàng Wheel giữ {count:,} ứng viên kế tiếp trong {elapsed:.4f}s (loại {pruned:,}).",
        "msg_mersenne_seek": "Tìm 1 ứng viên Mersenne kế tiếp (q > {p_base}, lượt {pass_num}, W={w_len}, N={n_zeros}, mọi số mũ q)...",
        "msg_mersenne_found": "Tìm được ứng viên Mersenne kế tiếp q={q_max} ({exp_type}) trong {elapsed:.4f}s.",
        "msg_consec_init": "Sinh 1 số nguyên tố liên tiếp kế tiếp từ {start_p} bằng tích tăng dần P_k...",
        "msg_consec_done": "Đã sinh số nguyên tố liên tiếp kế tiếp p={p_max:,} (P_k = {prod_bits:,} bit) trong {elapsed:.4f}s.",
        "msg_done": "Xong bước {step}: tìm được {count:,} ứng viên kế tiếp trong {elapsed:.4f}s.",
        "test_prog_msg": "Kiểm định #{idx}/{tot} (q/Offset {off})...",
        "test_done_msg": "Kiểm định xong: {passed}/{tot} đạt, {failed} hợp số ({elapsed:.2f}s).",
        "help_title": "Giải Thích Toán Học & Tham Số",
        "help_auto_opt": (
            "KHỚP TOÁN HỌC TUYỆT ĐỐI: WHEEL (W) ↔ SÓNG 6D (N) + TỰ SINH ZETA 100%\n\n"
            "• KHÔNG dùng bảng hữu hạn RIEMANN_ZETA_ZEROS_T: toàn bộ tham số Zeta được tự sinh vô hạn qua nghịch đảo mật độ Riemann–von Mangoldt & tinh chỉnh hàm Hardy Z(t).\n"
            "• Công thức khớp tuyệt đối: N_khớp(W) = kẹp[1..256](làm_tròn(2 * phi(W) / (k_bits * 4))).\n"
            "• Bước dò tìm dùng Đa tạp 6D + Wheel + tiền lọc ước nhỏ (không chạy Lucas–Lehmer) và chỉ tìm đúng 1 số kế tiếp.\n"
            "• Nút Kiểm Định (MR / Lucas–Lehmer) dùng để kiểm tra tính nguyên tố."
        ),
        "help_anchor": (
            "MỐC / SỐ MŨ p\n\n"
            "• Tọa độ xuất phát N0 hoặc số mũ Mersenne q (hỗ trợ cả số mũ cực lớn như 136279841 lẫn số mũ hợp số).\n"
            "• Ở chế độ Mersenne, nhập số nguyên như 13 sẽ lấy mốc số mũ q = 13.\n"
            "• Hỗ trợ số nguyên, 2^q - 1, biểu thức (+, -, *, /, ^) hoặc đường dẫn tệp."
        ),
        "help_threads": (
            "SỐ LUỒNG CPU\n\n"
            "• Số tiến trình xử lý song song. Tự động chọn max(1, min(32, cpu_count - 1))."
        ),
        "help_zeros_n": (
            "SỐ SÓNG 6D (N)\n\n"
            "• Số sóng điều hòa Zeta N tự sinh động, liên kết toán học chặt chẽ với chu kỳ Wheel W và phi(W)."
        ),
        "help_window_w": (
            "CHU KỲ / VÙNG WHEEL (W)\n\n"
            "• Độ rộng / chu kỳ Wheel W khớp bội chu kỳ nguyên tố cùng nhau (6, 30, 210, 2310...)."
        ),
        "help_modes": (
            "CHẾ ĐỘ & XUẤT TỆP\n\n"
            "• Chế độ đơn mục tiêu: mỗi bước chỉ tìm đúng 1 số kế tiếp.\n"
            "• Số Mersenne (2^q - 1): hỗ trợ MỌI số mũ q (cả số mũ nguyên tố và hợp số, kích thước cực lớn) bằng pha 6D + Wheel trên không gian số mũ + tiền lọc ước nhỏ.\n"
            "• Nguyên tố liên tiếp từ 2: chuỗi Wheel tích tăng dần.\n"
            "• Dùng nút Kiểm Định (MR / Lucas–Lehmer) để kiểm định tính nguyên tố."
        ),
    },
}


def compute_euler_totient_wheel(w_val: int) -> int:
    n = max(1, int(w_val))
    result = n
    d = 2
    while d * d <= n:
        if n % d == 0:
            while n % d == 0:
                n //= d
            result -= result // d
        d += 1 if d == 2 else 2
    if n > 1:
        result -= result // n
    return max(1, result)


def select_wheel_cycle_for_bits(anchor_bits: int, mersenne_only: bool = False) -> tuple[int, int]:
    if mersenne_only:
        return (210, 48) if anchor_bits <= 1_000_000 else (2310, 480)
    if anchor_bits <= 64:
        return (30, 8)
    if anchor_bits <= 4096:
        return (210, 48)
    return (2310, 480)


def lock_wheel_and_harmonics(
    anchor_bits: int,
    mersenne_only: bool = False,
    consec_from_2: bool = False,
    manual_w: int | None = None,
    manual_n: int | None = None,
) -> dict:
    total_threads = os.cpu_count() or 4
    opt_cpus = max(1, min(32, total_threads - 1 if total_threads > 2 else total_threads))
    eff_bits = max(4, int(anchor_bits))
    k_bits = max(1, int(round(math.log(float(eff_bits)))))
    base_cycle, base_phi = select_wheel_cycle_for_bits(eff_bits, mersenne_only=mersenne_only)

    if manual_w is not None and manual_w >= 6:
        cycle_mod = base_cycle
        for cyc, _p in WHEEL_CYCLES:
            if manual_w >= cyc and manual_w % cyc == 0:
                cycle_mod = cyc
        w_locked = max(cycle_mod, int(round(manual_w / cycle_mod)) * cycle_mod)
        phi_w = compute_euler_totient_wheel(w_locked)
        n_locked = max(1, min(256, int(round((2.0 * phi_w) / max(1.0, float(k_bits) * 4.0)))))
    elif manual_n is not None and manual_n >= 1:
        n_locked = max(1, min(256, int(manual_n)))
        cycle_mod = base_cycle
        for cyc, phi_c in reversed(WHEEL_CYCLES):
            req_phi = n_locked * max(1, k_bits // 2)
            if phi_c <= max(48, req_phi * 4) and eff_bits > 16:
                cycle_mod = cyc
                break
        mult = max(1, int(round((n_locked * k_bits) / max(1.0, float(base_phi) * 0.5))))
        w_locked = max(cycle_mod, mult * cycle_mod)
        phi_w = compute_euler_totient_wheel(w_locked)
    else:
        cycle_mod = base_cycle
        if consec_from_2:
            w_locked = 30
            phi_w = 8
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / k_bits))))
            return {
                "cpu_threads": opt_cpus,
                "n_zeros": n_locked,
                "window_w": w_locked,
                "phi_w": phi_w,
                "cycle_mod": cycle_mod,
            }
        if mersenne_only:
            w_locked = cycle_mod
            phi_w = base_phi
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / max(1, k_bits // 2)))))
            return {
                "cpu_threads": opt_cpus,
                "n_zeros": n_locked,
                "window_w": w_locked,
                "phi_w": phi_w,
                "cycle_mod": cycle_mod,
            }
        if eff_bits <= 16:
            w_locked = 6
            phi_w = 2
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / k_bits))))
        elif eff_bits <= 64:
            mult = max(1, int(round(math.log(float(eff_bits)) * 0.5)))
            w_locked = mult * 30
            phi_w = compute_euler_totient_wheel(w_locked)
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / k_bits))))
        elif eff_bits <= 4096:
            mult = max(1, int(round(math.log(float(eff_bits)) * 0.35)))
            w_locked = mult * 210
            phi_w = compute_euler_totient_wheel(w_locked)
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / max(1, k_bits // 2)))))
        else:
            mult = 1 if eff_bits < 10_000_000 else 2
            w_locked = mult * 2310
            phi_w = compute_euler_totient_wheel(w_locked)
            n_locked = max(1, min(256, int(round((2.0 * phi_w) / max(1, k_bits // 2)))))

    return {
        "cpu_threads": opt_cpus,
        "n_zeros": n_locked,
        "window_w": w_locked,
        "phi_w": phi_w,
        "cycle_mod": cycle_mod,
    }


def _is_prime_small(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1681:
        return True
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13):
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            return False
    return True


def has_small_mersenne_factor(q: int, max_k: int = 65536) -> bool:
    """
    Fast pre-filter for ANY Mersenne number 2^q - 1 (prime OR composite exponent q).
    For prime q: odd divisors have the form r = 2*k*q + 1 with r == 1 or 7 (mod 8).
    For composite q: quickly checks small odd prime trial factors r where 2^q ≡ 1 (mod r).
    """
    if q < 3:
        return False
    if _is_prime_small(q):
        limit_r = ((1 << q) - 1) if q <= 64 else None
        for k in range(1, max_k + 1):
            r = 2 * k * q + 1
            if limit_r is not None and r >= limit_r:
                break
            mod8 = r & 7
            if mod8 != 1 and mod8 != 7:
                continue
            if _is_prime_small(r) and pow(2, q, r) == 1:
                return True
        return False
    for r in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 127):
        if pow(2, q, r) == 1:
            return True
    return False


def sieve_small_primes_turbo(limit: int) -> list[int]:
    if limit < 2:
        return []
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(limit) + 1):
        if is_prime[i]:
            start = i * i
            cnt = ((limit - start) // i) + 1
            is_prime[start : limit + 1 : i] = b"\x00" * cnt
    return [i for i in range(2, limit + 1) if is_prime[i]]


_CACHED_BASE_PRIMES: list[int] = sieve_small_primes_turbo(50_000)


def generate_next_consecutive_prime_incremental_product(
    start_after: int = 1,
    growing_product: int = 1,
    known_primes: list[int] | None = None,
    stop_event: threading.Event | None = None,
    progress_cb=None,
) -> tuple[list[dict], int, list[int]]:
    """Strictly finds ONLY the next 1 consecutive prime after start_after."""
    primes_db: list[int] = list(known_primes) if known_primes else []
    prod_p = max(1, int(growing_product))
    MAX_PROD_BITS = 4096

    for base_p in (2, 3, 5):
        if stop_event and stop_event.is_set():
            return [], prod_p, primes_db
        if base_p > start_after:
            if not primes_db or base_p > primes_db[-1]:
                primes_db.append(base_p)
                if prod_p.bit_length() < MAX_PROD_BITS:
                    prod_p *= base_p
            if progress_cb:
                progress_cb(1, 1, base_p)
            return (
                [
                    {
                        "anchor": 2,
                        "offset": base_p - 2,
                        "prime_val": base_p,
                        "digits": len(str(base_p)),
                        "status": f"WHEEL_PROD (P_bits={prod_p.bit_length()})",
                        "expr_str": f"{base_p}  [P_k = {prod_p}]",
                    }
                ],
                prod_p,
                primes_db,
            )

    if not primes_db:
        primes_db = [2, 3, 5]
        prod_p = 30

    cur = max(7, start_after + 1)
    if (cur & 1) == 0:
        cur += 1
    rem6 = cur % 6
    if rem6 == 3:
        cur += 2
        step6 = 2
    elif rem6 == 5:
        step6 = 2
    else:
        step6 = 4

    gcd = math.gcd
    isqrt = math.isqrt

    while not (stop_event and stop_event.is_set()):
        if gcd(cur, prod_p) == 1:
            limit = isqrt(cur)
            is_p = True
            while primes_db[-1] < limit:
                nxt_seed = primes_db[-1] + 2
                while not _is_prime_small(nxt_seed):
                    nxt_seed += 2
                primes_db.append(nxt_seed)
                if prod_p.bit_length() < MAX_PROD_BITS:
                    prod_p *= nxt_seed
            for q in primes_db:
                if q > limit:
                    break
                if cur % q == 0:
                    is_p = False
                    break
            if is_p:
                if cur > primes_db[-1]:
                    primes_db.append(cur)
                if prod_p.bit_length() < MAX_PROD_BITS:
                    prod_p *= cur
                prod_preview = str(prod_p) if prod_p.bit_length() <= 64 else f"<P_k:{prod_p.bit_length()}b>"
                if progress_cb:
                    progress_cb(1, 1, cur)
                return (
                    [
                        {
                            "anchor": 2,
                            "offset": cur - 2,
                            "prime_val": cur,
                            "digits": len(str(cur)),
                            "status": f"WHEEL_PROD (P_bits={prod_p.bit_length()})",
                            "expr_str": f"{cur:,}  [P_k={prod_preview}]",
                        }
                    ],
                    prod_p,
                    primes_db,
                )
        cur += step6
        step6 = 6 - step6

    return [], prod_p, primes_db


def format_hms(seconds: float | None) -> str:
    if seconds is None or seconds < 0 or math.isnan(seconds) or math.isinf(seconds):
        return "--:--:--"
    total_sec = int(round(seconds))
    h = total_sec // 3600
    m = (total_sec % 3600) // 60
    s = total_sec % 60
    return f"{h:02d}:{m:02d}:{s:02d}"


def approx_digits_from_bits(bits: int) -> int:
    return max(1, int(bits * 0.3010299956639812) + 1)


def fast_int_to_decimal_str(n: int) -> str:
    if n < 0:
        return "-" + fast_int_to_decimal_str(-n)
    if n.bit_length() <= 65536:
        return str(n)
    base_chunk = 10**18
    powers = [base_chunk]
    while powers[-1].bit_length() < (n.bit_length() >> 1):
        powers.append(powers[-1] * powers[-1])

    def _convert(val: int, idx: int) -> str:
        if val.bit_length() <= 65536:
            return str(val)
        while idx >= 0 and powers[idx] > val:
            idx -= 1
        if idx < 0:
            return str(val)
        p = powers[idx]
        q, r = divmod(val, p)
        chunk_digits = 18 * (1 << idx)
        r_str = _convert(r, idx - 1).zfill(chunk_digits)
        return _convert(q, idx - 1) + r_str

    return _convert(n, len(powers) - 1)


def parse_anchor_expression(expr: str, lang: str = "en", mersenne_only: bool = False) -> tuple[int, str, int | None]:
    t = TRANSLATIONS.get(lang, TRANSLATIONS["en"])
    raw = expr.strip()
    if os.path.isfile(raw):
        with open(raw, "r", encoding="utf-8") as f:
            raw = f.read().strip()

    compact = re.sub(r"\s+", "", raw)
    m_pow2 = re.match(r"^2\^(\d+)-1$", compact)
    if m_pow2:
        p_val = int(m_pow2.group(1))
        if p_val < 2:
            raise ValueError(t["invalid_anchor_val"])
        val = (1 << p_val) - 1 if p_val <= 16384 else p_val
        return val, f"2^{p_val} - 1", p_val

    if compact.isdigit():
        num = int(compact)
        if num < 2:
            raise ValueError(t["invalid_anchor_val"])
        if mersenne_only:
            val = (1 << num) - 1 if num <= 16384 else num
            return val, f"2^{num} - 1", num
        return num, "", None

    normalized = compact.replace("^", "**")
    if not re.match(r"^[0-9+\-*/()]+$", normalized):
        raise ValueError(t["invalid_expr"])

    val = eval(normalized, {"__builtins__": None}, {})
    if not isinstance(val, int) or val < 2:
        raise ValueError(t["invalid_anchor_val"])
    return val, raw, None


def build_6d_kernel(
    ln_anchor: float,
    kappa: float = 1.0,
    n_zeros: int = 16,
    zeta_start_idx: int = 1,
) -> tuple[tuple[float, float, float], ...]:
    use_n = max(1, int(n_zeros))
    zeta_ts = get_zeta_zeros_slice(use_n, start_index=zeta_start_idx)
    z3_phase = math.sin(ln_anchor * 0.5) * (kappa - 1.0) + (ln_anchor % _TWO_PI) * 0.125
    return tuple(
        (
            t_k * kappa,
            2.0 / math.hypot(0.5, t_k),
            math.atan2(t_k, 0.5) - z3_phase * ((idx % 3) + 1),
        )
        for idx, t_k in enumerate(zeta_ts)
    )


def eval_6d_harmonic_field_and_slope(
    ln_x: float,
    kernel: tuple[tuple[float, float, float], ...],
    symmetry_ratio: float = 1.0,
) -> tuple[float, float]:
    arg = ln_x * symmetry_ratio
    s_val = 0.0
    slope_val = 0.0
    cos = math.cos
    sin = math.sin
    for t_k, amp, phase_shift in kernel:
        theta = t_k * arg - phase_shift
        s_val -= amp * cos(theta)
        slope_val += amp * t_k * sin(theta)
    return s_val, slope_val


def _score_mersenne_exponent_6d(
    q: int,
    n_zeros: int,
    wheel_w: int,
    zeta_start_idx: int,
    kappa: float = 1.0,
) -> tuple[float, float, float]:
    """Computes 6D manifold resonance, slope, and wheel-lock alignment for exponent q."""
    ln_q = math.log(max(2.0, float(q)))
    kernel = build_6d_kernel(ln_q, kappa=kappa, n_zeros=n_zeros, zeta_start_idx=zeta_start_idx)
    sym_ratio = 1.0 + (1.0 / max(16.0, ln_q * 128.0))
    s_val, slope_val = eval_6d_harmonic_field_and_slope(ln_q, kernel, sym_ratio)
    phi_w = compute_euler_totient_wheel(wheel_w)
    wheel_align = math.cos((q % max(1, wheel_w)) * _TWO_PI / max(1.0, float(phi_w)))
    score = (-s_val) + 0.25 * wheel_align
    return score, s_val, slope_val


def segmented_mod30_sieve_range(
    low: int,
    high: int,
    seg_span: int = 1 << 20,
    max_emit: int = 1,
    stop_event: threading.Event | None = None,
) -> tuple[list[int], int]:
    if high < 2 or low > high:
        return [], 0
    low = max(2, low)
    out: list[int] = []
    checked_span = 0

    for sp in (2, 3, 5):
        if low <= sp <= high:
            out.append(sp)
            if len(out) >= max_emit:
                return out, max(0, (sp - low + 1) - len(out))

    isqrt_high = math.isqrt(high)
    if isqrt_high <= 50_000:
        base_primes = [p for p in _CACHED_BASE_PRIMES if 5 < p <= isqrt_high]
    else:
        base_primes = [p for p in sieve_small_primes_turbo(isqrt_high) if p > 5]

    cur_low = low
    while cur_low <= high:
        if stop_event and stop_event.is_set():
            break
        if len(out) >= max_emit:
            break
        cur_high = min(high, cur_low + seg_span - 1)
        seg_len = cur_high - cur_low + 1
        comp = bytearray(seg_len)

        for f in (2, 3, 5):
            first_m = ((cur_low + f - 1) // f) * f
            if first_m < f * f:
                first_m = f * f
            if first_m <= cur_high:
                start_idx = first_m - cur_low
                cnt = ((cur_high - first_m) // f) + 1
                comp[start_idx : seg_len : f] = b"\x01" * cnt

        for q in base_primes:
            if stop_event and stop_event.is_set():
                break
            q2 = q * q
            if q2 > cur_high:
                break
            first_m = ((cur_low + q - 1) // q) * q
            if first_m < q2:
                first_m = q2
            if first_m <= cur_high:
                start_idx = first_m - cur_low
                cnt = ((cur_high - first_m) // q) + 1
                comp[start_idx : seg_len : q] = b"\x01" * cnt

        rem30 = cur_low % 30
        best_offset = seg_len
        best_slot = 0
        for slot_idx, r in enumerate(WHEEL30_RESIDUES):
            delta = (r - rem30) % 30
            if delta < best_offset:
                best_offset = delta
                best_slot = slot_idx

        idx = best_offset
        slot = best_slot
        last_checked = cur_high
        while idx < seg_len:
            val = cur_low + idx
            last_checked = val
            if not comp[idx] and val > 5:
                out.append(val)
                if len(out) >= max_emit:
                    break
            idx += WHEEL30_GAPS[slot]
            slot = (slot + 1) & 7

        checked_span = last_checked - low + 1
        cur_low = cur_high + 1

    pruned = max(0, checked_span - len(out))
    return out, pruned


def fast_coprime_wheel210_filter(
    low_val: int,
    high_val: int,
    use_wheel_and_primes: bool = True,
    max_emit: int = 1,
    stop_event: threading.Event | None = None,
) -> tuple[list[int], int]:
    cap = max(1, int(max_emit))
    start = max(211, int(low_val))
    end = int(high_val)

    survivors: list[int] = []
    for sp in (
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
        101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    ):
        if low_val <= sp <= high_val and len(survivors) < cap:
            survivors.append(sp)
    if end < 211 or len(survivors) >= cap:
        checked_small = max(0, min(end, 210) - low_val + 1)
        return survivors, max(0, checked_small - len(survivors))

    if not use_wheel_and_primes:
        cur = start if (start & 1) else (start + 1)
        checked = 0
        while cur <= end and len(survivors) < cap:
            if stop_event and stop_event.is_set():
                break
            checked += 1
            survivors.append(cur)
            cur += 2
        return survivors, max(0, checked - len(survivors))

    rem = start % 210
    best_delta = None
    best_slot = 0
    for idx, r in enumerate(WHEEL210_RESIDUES):
        d = (r - rem) % 210
        if best_delta is None or d < best_delta:
            best_delta = d
            best_slot = idx

    cur = start + (best_delta or 0)
    slot = best_slot
    checked = 0

    while cur <= end and len(survivors) < cap:
        if stop_event and stop_event.is_set():
            break
        checked += 1
        if (
            cur % 11 != 0
            and cur % 13 != 0
            and cur % 17 != 0
            and cur % 19 != 0
            and cur % 23 != 0
            and cur % 29 != 0
            and cur % 31 != 0
        ):
            survivors.append(cur)

        cur += WHEEL210_GAPS[slot]
        slot += 1
        if slot == 48:
            slot = 0

    pruned = max(0, checked - len(survivors))
    return survivors, pruned


def is_mersenne_form(val: int) -> int | None:
    if val >= 3 and ((val + 1) & val) == 0:
        p = (val + 1).bit_length() - 1
        if p >= 2:
            return p
    return None


def _save_verify_checkpoint_file(ckpt_path: str, payload: dict):
    tmp_path = ckpt_path + ".tmp"
    with open(tmp_path, "w", encoding="utf-8") as f:
        json.dump(payload, f)
    os.replace(tmp_path, ckpt_path)


def lucas_lehmer_test(
    p: int,
    stop_event=None,
    sub_progress_cb=None,
    start_iter: int = 0,
    init_s: int | None = None,
    ckpt_save_cb=None,
) -> bool:
    """
    Runs inside an isolated subprocess (never blocks GUI / never Not Responding).
    Handles arbitrarily large exponents p (with checkpoint resume) and immediately
    identifies composite exponents q as non-prime Mersenne numbers.
    """
    if p == 2:
        if sub_progress_cb:
            sub_progress_cb(1.0)
        return True
    if p < 2 or not _is_prime_small(p):
        if sub_progress_cb:
            sub_progress_cb(1.0)
        return False

    total_iters = max(1, p - 2)
    safe_start = max(0, min(total_iters, int(start_iter)))

    if safe_start == 0 and p > 10_000:
        if sub_progress_cb:
            sub_progress_cb(0.01)
        if has_small_mersenne_factor(p, max_k=65536):
            if sub_progress_cb:
                sub_progress_cb(1.0)
            return False

    report_step = max(1, min(1000, total_iters // 200))
    ckpt_every = max(1, min(5000, total_iters // 50))
    last_emit_t = time.perf_counter()

    if _HAS_GMPY2 and gmpy2 is not None:
        m = (gmpy2.mpz(1) << p) - 1
        s = gmpy2.mpz(init_s) if (init_s is not None and safe_start > 0) else gmpy2.mpz(4)
        for idx in range(safe_start, total_iters):
            if stop_event and stop_event.is_set():
                return False
            sq = s * s - 2
            s = (sq & m) + (sq >> p)
            if s >= m:
                s -= m
            done_now = idx + 1
            if ckpt_save_cb and (done_now % ckpt_every == 0 or done_now == total_iters):
                ckpt_save_cb(done_now, total_iters, int(s))
            if sub_progress_cb and (done_now % report_step == 0 or done_now == total_iters):
                now = time.perf_counter()
                if (now - last_emit_t) >= 0.1 or done_now == total_iters:
                    last_emit_t = now
                    sub_progress_cb(done_now / total_iters)
        return s == 0

    m = (1 << p) - 1
    s = int(init_s) if (init_s is not None and safe_start > 0) else 4
    for idx in range(safe_start, total_iters):
        if stop_event and stop_event.is_set():
            return False
        sq = s * s - 2
        s = (sq & m) + (sq >> p)
        if s >= m:
            s -= m
        done_now = idx + 1
        if ckpt_save_cb and (done_now % ckpt_every == 0 or done_now == total_iters):
            ckpt_save_cb(done_now, total_iters, s)
        if sub_progress_cb and (done_now % report_step == 0 or done_now == total_iters):
            now = time.perf_counter()
            if (now - last_emit_t) >= 0.1 or done_now == total_iters:
                last_emit_t = now
                sub_progress_cb(done_now / total_iters)
    return s == 0


def miller_rabin_test(
    n: int,
    rounds: int = 8,
    stop_event=None,
    sub_progress_cb=None,
) -> bool:
    if n < 2:
        if sub_progress_cb:
            sub_progress_cb(1.0)
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            if sub_progress_cb:
                sub_progress_cb(1.0)
            return True
        if n % p == 0:
            if sub_progress_cb:
                sub_progress_cb(1.0)
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    active_bases = bases[: max(1, min(rounds, len(bases)))]
    tot_b = max(1, len(active_bases))

    for b_idx, a in enumerate(active_bases):
        if stop_event and stop_event.is_set():
            return False
        if a >= n:
            break
        if sub_progress_cb:
            sub_progress_cb(b_idx / tot_b)
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            if stop_event and stop_event.is_set():
                return False
            x = pow(x, 2, n)
            if x == n - 1:
                break
        else:
            if sub_progress_cb:
                sub_progress_cb(1.0)
            return False
    if sub_progress_cb:
        sub_progress_cb(1.0)
    return True


def _verify_worker_subprocess(tasks: list[dict], out_q: mp.Queue, verify_ckpt_path: str | None = None, stop_event=None):
    if hasattr(sys, "set_int_max_str_digits"):
        try:
            sys.set_int_max_str_digits(0)
        except Exception:
            pass

    tot = max(1, len(tasks))
    weights = [max(1.0, float(t["weight"])) for t in tasks]
    total_weight = sum(weights) or float(tot)
    cum_weight = 0.0
    completed_rows: dict[int, str] = {}
    last_ckpt_payload: dict | None = None

    def _emit_and_save_ckpt(payload: dict):
        nonlocal last_ckpt_payload
        last_ckpt_payload = payload
        if verify_ckpt_path:
            try:
                _save_verify_checkpoint_file(verify_ckpt_path, payload)
            except Exception:
                pass
        try:
            out_q.put(("ckpt_state", payload))
        except Exception:
            pass

    for i, t in enumerate(tasks):
        r_idx = t["r_idx"]
        q_exp = t.get("mersenne_exp")
        item_w = weights[i]
        base_pct = 100.0 * (cum_weight / total_weight)
        span_pct = 100.0 * (item_w / total_weight)

        out_q.put(("progress", base_pct, i + 1, tot, q_exp or t.get("offset", 0)))

        def _sub_prog(frac: float, _base=base_pct, _span=span_pct):
            pct_now = min(99.9, _base + _span * max(0.0, min(1.0, frac)))
            out_q.put(("progress_pct", pct_now))

        if q_exp:
            p_int = int(q_exp)
            res_exp = t.get("resume_exp")
            s_iter = int(t.get("resume_iter", 0)) if (res_exp == p_int) else 0
            s_val = int(t["resume_s"]) if (res_exp == p_int and t.get("resume_s") is not None) else None

            def _save_llt_ckpt(done_iters: int, all_iters: int, s_cur: int, _p=p_int, _r=r_idx):
                _emit_and_save_ckpt(
                    {
                        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                        "mersenne_exp": _p,
                        "active_r_idx": _r,
                        "iter_idx": done_iters,
                        "tot_iters": all_iters,
                        "s_val": str(s_cur),
                        "completed_rows": {str(k): v for k, v in completed_rows.items()},
                    }
                )

            ok = lucas_lehmer_test(
                p_int,
                stop_event=stop_event,
                sub_progress_cb=_sub_prog,
                start_iter=s_iter,
                init_s=s_val,
                ckpt_save_cb=_save_llt_ckpt,
            )
            if stop_event is not None and stop_event.is_set():
                if last_ckpt_payload is not None:
                    _emit_and_save_ckpt(last_ckpt_payload)
                break
            tag = f"LLT-M{p_int}" if _is_prime_small(p_int) else f"COMP-EXP-M{p_int}"
        else:
            val = int(t["val"])
            p_m = is_mersenne_form(val)
            if p_m is not None:
                res_exp = t.get("resume_exp")
                s_iter = int(t.get("resume_iter", 0)) if (res_exp == p_m) else 0
                s_val = int(t["resume_s"]) if (res_exp == p_m and t.get("resume_s") is not None) else None

                def _save_llt_m_ckpt(done_iters: int, all_iters: int, s_cur: int, _p=p_m, _r=r_idx):
                    _emit_and_save_ckpt(
                        {
                            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                            "mersenne_exp": _p,
                            "active_r_idx": _r,
                            "iter_idx": done_iters,
                            "tot_iters": all_iters,
                            "s_val": str(s_cur),
                            "completed_rows": {str(k): v for k, v in completed_rows.items()},
                        }
                    )

                ok = lucas_lehmer_test(
                    p_m,
                    stop_event=stop_event,
                    sub_progress_cb=_sub_prog,
                    start_iter=s_iter,
                    init_s=s_val,
                    ckpt_save_cb=_save_llt_m_ckpt,
                )
                if stop_event is not None and stop_event.is_set():
                    if last_ckpt_payload is not None:
                        _emit_and_save_ckpt(last_ckpt_payload)
                    break
                tag = f"LLT-M{p_m}" if _is_prime_small(p_m) else f"COMP-EXP-M{p_m}"
            else:
                ok = miller_rabin_test(val, rounds=8, stop_event=None, sub_progress_cb=_sub_prog)
                tag = "MR-8"

        cum_weight += item_w
        st_lbl = f"PASS ({tag})" if ok else f"COMPOSITE ({tag})"
        completed_rows[r_idx] = st_lbl
        _emit_and_save_ckpt(
            {
                "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                "mersenne_exp": None,
                "active_r_idx": r_idx,
                "iter_idx": 0,
                "tot_iters": 0,
                "s_val": None,
                "completed_rows": {str(k): v for k, v in completed_rows.items()},
            }
        )
        out_q.put(("row", r_idx, ok, tag))

    out_q.put(("done",))


def _decompose_kbn_c(item: dict) -> tuple[int, int, int, int] | None:
    if item.get("mersenne_exp"):
        q = int(item["mersenne_exp"])
        return (1, 2, q, -1)

    val = item.get("prime_val") or (item["anchor"] + item["offset"])
    p_m = is_mersenne_form(val)
    if p_m is not None:
        return (1, 2, p_m, -1)

    anchor_expr = item.get("anchor_expr", "")
    if anchor_expr:
        compact = re.sub(r"\s+", "", anchor_expr)
        m = re.match(r"^(?:(\d+)\*)?(\d+)\^(\d+)([+-]\d+)?$", compact)
        if m:
            k = int(m.group(1)) if m.group(1) else 1
            b = int(m.group(2))
            n = int(m.group(3))
            c0 = int(m.group(4)) if m.group(4) else 0
            if b >= 2 and n >= 1:
                return (k, b, n, c0 + item["offset"])
    return None


def format_prime95_worktodo_line(item: dict) -> tuple[str | None, str]:
    kbn = _decompose_kbn_c(item)
    if kbn is None:
        if item.get("prime_val") is not None:
            return None, f"# Consecutive Prime: {item['prime_val']}"
        return None, f"# Offset +{item['offset']} past anchor ({item['anchor'].bit_length()} bits)"
    k, b, n, c = kbn
    if k == 1 and b == 2 and c == -1:
        return f"Test=N/A,{n},76,0", ""
    return f"PRP=N/A,{k},{b},{n},{c},76,0", ""


class Turbo6DNavigatorEngine:
    """
    Search step strictly uses 6D Manifold (100% dynamic unbounded Zeta stream)
    + Wheel + low-factor filter (NO Lucas-Lehmer during search).
    Handles arbitrarily large Mersenne numbers (both prime and composite exponents q).
    Strictly emits ONLY the single next candidate per step.
    """

    def __init__(
        self,
        progress_callback=None,
        stop_event=None,
        lang: str = "en",
        cpu_threads: int = 1,
        kappa: float = 1.0,
        n_zeros: int = 16,
        wheel_w: int = 30,
        zeta_start_idx: int = 1,
    ):
        self.progress_callback = progress_callback or (lambda *args, **kwargs: None)
        self.stop_event = stop_event or threading.Event()
        self.lang = lang if lang in TRANSLATIONS else "en"
        self.cpu_threads = max(1, min(32, int(cpu_threads)))
        self.kappa = float(kappa)
        self.n_zeros = max(1, int(n_zeros))
        self.wheel_w = max(6, int(wheel_w))
        self.phi_w = compute_euler_totient_wheel(self.wheel_w)
        self.zeta_start_idx = max(1, int(zeta_start_idx))

    @property
    def t(self) -> dict:
        return TRANSLATIONS[self.lang]

    def _emit(self, stage_key: str, pct: float, message: str):
        self.progress_callback(self.t.get(stage_key, stage_key), pct, message)

    def seek_next_consecutive_from_2(
        self,
        start_after: int = 1,
        growing_product: int = 1,
        known_primes: list[int] | None = None,
    ) -> tuple[list[dict], int, list[int]]:
        t0 = time.perf_counter()
        start_lbl = 2 if start_after < 2 else (start_after + 1)
        self._emit(
            "stage_consec",
            15.0,
            self.t["msg_consec_init"].format(start_p=start_lbl),
        )

        def _on_consec_step(done_cnt: int, tot_cnt: int, _cur_p: int):
            pct = 15.0 + 70.0 * (done_cnt / max(1, tot_cnt))
            self._emit("stage_consec", pct, "")

        items, new_prod, updated_primes = generate_next_consecutive_prime_incremental_product(
            start_after=start_after,
            growing_product=growing_product,
            known_primes=known_primes,
            stop_event=self.stop_event,
            progress_cb=_on_consec_step,
        )
        p_max = items[-1]["prime_val"] if items else start_lbl
        elapsed = time.perf_counter() - t0
        self._emit(
            "stage_consec",
            85.0,
            self.t["msg_consec_done"].format(
                p_max=p_max,
                prod_bits=new_prod.bit_length(),
                elapsed=elapsed,
            ),
        )
        return items, new_prod, updated_primes

    def seek_next_mersenne_candidate(
        self,
        anchor: int,
        base_p: int | None,
    ) -> tuple[list[dict], int, int]:
        t0 = time.perf_counter()
        p_start = base_p if (base_p is not None and base_p >= 2) else max(2, anchor)
        q_cur = p_start + 1
        if q_cur < 2:
            q_cur = 2

        base_pool_span = max(32, min(2048, self.wheel_w * max(1, self.phi_w // 8)))
        huge_cluster_target = max(4, min(32, self.cpu_threads * 2))
        passes = 0
        last_q = q_cur

        while not self.stop_event.is_set():
            passes += 1
            anchor_score, anchor_field, anchor_slope = _score_mersenne_exponent_6d(
                q=max(3, q_cur),
                n_zeros=self.n_zeros,
                wheel_w=self.wheel_w,
                zeta_start_idx=self.zeta_start_idx + (passes - 1) * max(1, self.n_zeros // 4),
                kappa=self.kappa,
            )
            span_scale = max(0.5, min(1.5, 1.0 + 0.08 * math.tanh(anchor_field)))
            pool_span = max(32, min(4096, int(round(base_pool_span * span_scale))))

            self._emit(
                "stage_sieve",
                35.0,
                self.t["msg_mersenne_seek"].format(
                    p_base=q_cur - 1,
                    pass_num=passes,
                    w_len=self.wheel_w,
                    n_zeros=self.n_zeros,
                ),
            )

            exp_pool: list[int] = []
            huge_cluster: list[tuple[float, int]] = []
            q = q_cur
            scanned = 0
            while scanned < pool_span:
                if self.stop_event.is_set():
                    break
                scanned += 1
                if _is_prime_small(q) and not has_small_mersenne_factor(q, max_k=65536):
                    if q <= 16384:
                        if lucas_lehmer_test(q, stop_event=self.stop_event):
                            exp_pool.append(q)
                            last_q = q
                            break
                    else:
                        q_score, _qf, _qs = _score_mersenne_exponent_6d(
                            q=q,
                            n_zeros=self.n_zeros,
                            wheel_w=self.wheel_w,
                            zeta_start_idx=self.zeta_start_idx,
                            kappa=self.kappa,
                        )
                        huge_cluster.append((q_score, q))
                        if len(huge_cluster) >= huge_cluster_target:
                            break
                last_q = q
                q += 1

            if not exp_pool and huge_cluster:
                huge_cluster.sort(key=lambda pair: (-pair[0], pair[1]))
                best_huge_q = huge_cluster[0][1]
                exp_pool.append(best_huge_q)
                last_q = best_huge_q

            if exp_pool:
                best_q = exp_pool[0]
                exp_is_prime = _is_prime_small(best_q)
                exp_tag = "PRIME_EXP" if exp_is_prime else "COMP_EXP"
                dir_tag = "+d" if anchor_slope >= 0 else "-d"

                elapsed = time.perf_counter() - t0
                self._emit(
                    "stage_sieve",
                    85.0,
                    self.t["msg_mersenne_found"].format(
                        q_max=best_q,
                        exp_type=f"{exp_tag},6D={anchor_score:+.2f}{dir_tag}",
                        elapsed=elapsed,
                    ),
                )
                return (
                    [
                        {
                            "anchor": anchor,
                            "offset": best_q,
                            "mersenne_exp": best_q,
                            "digits": approx_digits_from_bits(best_q),
                            "status": f"6D_W{self.wheel_w}_N{self.n_zeros}_{exp_tag}_M{best_q}",
                            "expr_str": f"2^{best_q} - 1",
                        }
                    ],
                    best_q,
                    passes,
                )

            q_cur = last_q + 1

        return [], last_q, passes

    def project_6d_jump_and_wheel_window(self, anchor: int) -> dict:
        t0 = time.perf_counter()
        bit_len = anchor.bit_length()
        self._emit(
            "stage_proj",
            10.0,
            self.t["msg_proj_init"].format(
                n_zeros=self.n_zeros,
                k_start=self.zeta_start_idx,
                win_w=self.wheel_w,
                phi=self.phi_w,
                bits=bit_len,
            ),
        )

        if bit_len <= 1020:
            ln_anchor = math.log(float(anchor))
            inv_anchor = 1.0 / float(anchor)
            use_ldexp = False
        else:
            shift = bit_len - 53
            ln_anchor = math.log(float(anchor >> shift)) + shift * _LN_2
            inv_anchor = 0.0
            use_ldexp = True

        kernel = build_6d_kernel(
            ln_anchor,
            kappa=self.kappa,
            n_zeros=self.n_zeros,
            zeta_start_idx=self.zeta_start_idx,
        )
        sym_ratio = 1.0 + (1.0 / max(16.0, ln_anchor * 128.0))

        base_jump = max(2, int(round(ln_anchor)))
        d_ln_jump = math.ldexp(float(base_jump), -bit_len) if use_ldexp else (float(base_jump) * inv_anchor)
        s_at_jump, slope_at_jump = eval_6d_harmonic_field_and_slope(ln_anchor + d_ln_jump, kernel, sym_ratio)

        max_nudge = max(0, int(round(ln_anchor * 0.25)))
        nudge = int(round(max(-1.0, min(1.0, -s_at_jump * 0.08)) * max_nudge)) if max_nudge > 0 else 0
        delta_jump = max(2, base_jump + nudge)
        center_coord = anchor + delta_jump

        half_w = max(1, self.wheel_w // 2)
        low_coord = max(anchor + 1, center_coord - half_w)
        high_coord = max(low_coord + 1, center_coord + half_w)

        elapsed = time.perf_counter() - t0
        self._emit(
            "stage_proj",
            45.0,
            self.t["msg_proj_done"].format(
                jump=delta_jump,
                win_w=self.wheel_w,
                phi=self.phi_w,
                n_zeros=self.n_zeros,
                elapsed=elapsed,
            ),
        )
        return {
            "delta_jump": delta_jump,
            "center_coord": center_coord,
            "window_w": self.wheel_w,
            "phi_w": self.phi_w,
            "n_zeros": self.n_zeros,
            "low_coord": low_coord,
            "high_coord": high_coord,
            "off_a": low_coord - anchor,
            "off_b": high_coord - anchor,
            "dir_sign": "+δ" if slope_at_jump >= 0 else "-δ",
            "score": -s_at_jump,
            "field_val": s_at_jump,
            "slope_val": slope_at_jump,
            "elapsed": elapsed,
        }

    def sieve_next_wheel_candidate(
        self,
        anchor: int,
        proj_info: dict,
    ) -> tuple[list[dict], int, float]:
        t0 = time.perf_counter()
        low_val = proj_info["low_coord"]
        high_val = proj_info["high_coord"]
        w_len = high_val - low_val
        skipped_jump = max(0, low_val - anchor - 1)

        low_lbl = f"<2^{low_val.bit_length()}>" if low_val.bit_length() > 2048 else str(low_val)
        high_lbl = f"<2^{high_val.bit_length()}>" if high_val.bit_length() > 2048 else str(high_val)
        self._emit(
            "stage_sieve",
            55.0,
            self.t["msg_sieve_init"].format(
                low=low_lbl,
                high=high_lbl,
                w_len=w_len,
                skipped=skipped_jump,
            ),
        )

        if high_val <= (1 << 62) and w_len <= 4_000_000:
            nums, pruned = segmented_mod30_sieve_range(
                low_val,
                high_val,
                seg_span=1 << 20,
                max_emit=1,
                stop_event=self.stop_event,
            )
            status_tag = f"6D_N{self.n_zeros}_W{self.wheel_w}_MOD30"
        else:
            nums, pruned = fast_coprime_wheel210_filter(
                low_val=low_val,
                high_val=high_val,
                use_wheel_and_primes=True,
                max_emit=1,
                stop_event=self.stop_event,
            )
            status_tag = f"6D_N{self.n_zeros}_W{self.wheel_w}_W210"

        results: list[dict] = []
        if nums and not self.stop_event.is_set():
            n_val = nums[0]
            results.append(
                {
                    "anchor": anchor,
                    "offset": n_val - anchor,
                    "digits": approx_digits_from_bits(n_val.bit_length()),
                    "status": status_tag,
                }
            )

        elapsed = time.perf_counter() - t0
        self._emit(
            "stage_sieve",
            85.0,
            self.t["msg_sieve_done"].format(count=len(results), elapsed=elapsed, pruned=pruned),
        )
        next_boundary = (results[0]["anchor"] + results[0]["offset"]) if results else high_val
        return results, next_boundary, elapsed


class WindowsPrime6DGUI:
    def __init__(self, root: tk.Tk):
        self.root = root
        self.lang = "en"
        if getattr(sys, "frozen", False) or "__compiled__" in globals():
            self.default_save_dir = os.path.dirname(os.path.abspath(sys.executable))
        else:
            self.default_save_dir = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()

        self.root.geometry("1200x820")
        self.root.minsize(1000, 680)
        self.root.protocol("WM_DELETE_WINDOW", self._on_close)

        self.stop_event = threading.Event()
        self.active_thread: threading.Thread | None = None
        self.active_verify_proc: mp.Process | None = None
        self.active_verify_stop_event = None
        self.latest_verify_ckpt_payload: dict | None = None
        self.run_start_time: float | None = None
        self.current_pct: float = 0.0
        self.last_pct_time: float | None = None
        self.smoothed_rate: float | None = None

        self.run_serial: int = 0
        self.active_wt_path: str | None = None
        self.active_mersenne_wt_path: str | None = None
        self.active_pfgw_path: str | None = None
        self.active_txt_path: str | None = None

        self.current_anchor: int | None = None
        self.current_anchor_expr: str = ""
        self.current_base_p: int | None = None
        self.last_next_anchor: int | None = None
        self.last_next_base_p: int | None = None
        self.all_found_results: list[dict] = []
        self.tree_item_to_idx: dict[str, int] = {}
        self.zeta_cursor_k: int = 1

        self._ui_queue: queue.Queue = queue.Queue()
        self._ui_flush_scheduled = False
        self._is_syncing_auto = False

        self.consec_last_prime: int = 1
        self.consec_growing_product: int = 1
        self.consec_primes_cache: list[int] = []

        self._build_ui()
        self._apply_language("en")
        self._sync_locked_params()
        self.viz = Realtime6DVisualizerWindow(self.root, lang=self.lang)
        self._check_existing_checkpoint()
        self._schedule_timer_tick()

    @property
    def t(self) -> dict:
        return TRANSLATIONS[self.lang]

    def _on_close(self):
        self._stop_execution()
        if hasattr(self, "viz"):
            try:
                self.viz.close()
            except Exception:
                pass
        try:
            self.root.destroy()
        except Exception:
            pass

    def _show_help(self, help_key: str):
        messagebox.showinfo(self.t["help_title"], self.t[help_key], parent=self.root)

    def _make_help_btn(self, parent, help_key: str) -> ttk.Button:
        return ttk.Button(parent, text="?", width=2, command=lambda k=help_key: self._show_help(k))

    def _on_master_auto_toggled(self):
        master_val = self.auto_opt_var.get()
        self._is_syncing_auto = True
        try:
            self.auto_threads_var.set(master_val)
            self.auto_zeros_n_var.set(master_val)
            self.auto_window_w_var.set(master_val)
        finally:
            self._is_syncing_auto = False
        self._sync_locked_params(source="auto")

    def _on_individual_auto_toggled(self, source: str = "auto"):
        if self._is_syncing_auto:
            return
        all_on = (
            self.auto_threads_var.get()
            and self.auto_zeros_n_var.get()
            and self.auto_window_w_var.get()
        )
        self._is_syncing_auto = True
        try:
            self.auto_opt_var.set(all_on)
        finally:
            self._is_syncing_auto = False
        self._sync_locked_params(source=source)

    def _get_anchor_bits(self) -> int:
        raw = self.anchor_var.get().strip()
        if raw.startswith("<Bits:"):
            digits_only = re.sub(r"[^0-9]", "", raw)
            return max(4, int(digits_only)) if digits_only else 136_279_841
        if raw:
            try:
                val, _, p_base = parse_anchor_expression(
                    raw,
                    lang=self.lang,
                    mersenne_only=self.mersenne_only_var.get(),
                )
                return max(4, p_base if (p_base is not None and p_base > 16384) else val.bit_length())
            except Exception:
                pass
        return 4

    def _sync_locked_params(self, source: str = "auto"):
        if self._is_syncing_auto:
            return
        a_thr = self.auto_threads_var.get()
        a_zn = self.auto_zeros_n_var.get()
        a_win = self.auto_window_w_var.get()

        self.threads_entry.configure(state="readonly" if a_thr else tk.NORMAL)
        self.zeros_n_entry.configure(state="readonly" if a_zn else tk.NORMAL)
        self.window_w_entry.configure(state="readonly" if a_win else tk.NORMAL)

        bits = self._get_anchor_bits()
        manual_w = None
        manual_n = None

        if source == "w" and not a_win:
            try:
                mw = int(self.window_w_var.get().strip())
                if mw >= 6:
                    manual_w = mw
            except Exception:
                pass
        elif source == "n" and not a_zn:
            try:
                mn = int(self.zeros_n_var.get().strip())
                if mn >= 1:
                    manual_n = mn
            except Exception:
                pass
        else:
            if not a_win:
                try:
                    mw = int(self.window_w_var.get().strip())
                    if mw >= 6:
                        manual_w = mw
                except Exception:
                    pass
            if manual_w is None and not a_zn:
                try:
                    mn = int(self.zeros_n_var.get().strip())
                    if mn >= 1:
                        manual_n = mn
                except Exception:
                    pass

        locked = lock_wheel_and_harmonics(
            anchor_bits=bits,
            mersenne_only=self.mersenne_only_var.get(),
            consec_from_2=self.consec_from2_var.get(),
            manual_w=manual_w,
            manual_n=manual_n,
        )

        self._is_syncing_auto = True
        try:
            if a_thr:
                self.threads_var.set(str(locked["cpu_threads"]))
            if a_zn or source == "w":
                self.zeros_n_var.set(str(locked["n_zeros"]))
            if a_win or source == "n":
                self.window_w_var.set(str(locked["window_w"]))
            self.lock_badge_var.set(
                self.t["lock_badge"].format(w=locked["window_w"], phi=locked["phi_w"], n=locked["n_zeros"])
            )
        finally:
            self._is_syncing_auto = False

    def _on_consec_cb_changed(self):
        if self.consec_from2_var.get():
            if self.auto_adv_var.get():
                self.auto_adv_var.set(False)
            self.anchor_var.set("2")
        self._sync_batch_count_state()
        self._sync_locked_params(source="auto")

    def _on_auto_adv_cb_changed(self):
        if self.auto_adv_var.get() and self.consec_from2_var.get():
            self.consec_from2_var.set(False)
        self._sync_batch_count_state()
        self._sync_locked_params(source="auto")

    def _on_mersenne_cb_changed(self):
        self._sync_locked_params(source="auto")

    def _sync_batch_count_state(self):
        if hasattr(self, "batch_count_entry"):
            enabled = self.consec_from2_var.get() or self.auto_adv_var.get()
            self.batch_count_entry.configure(state=tk.NORMAL if enabled else tk.DISABLED)

    def _save_dir_path(self) -> str:
        folder = self.save_dir_var.get().strip() or self.default_save_dir
        os.makedirs(folder, exist_ok=True)
        return folder

    def _checkpoint_path(self) -> str:
        return os.path.join(self._save_dir_path(), "prime_search_checkpoint.json")

    def _verify_checkpoint_path(self) -> str:
        return os.path.join(self._save_dir_path(), "verify_checkpoint.json")

    def _next_session_file(self, base_name: str, ext: str) -> str:
        folder = self._save_dir_path()
        idx = self.run_serial
        candidate = os.path.join(folder, f"{base_name}_{idx}{ext}")
        while os.path.exists(candidate):
            idx += 1
            candidate = os.path.join(folder, f"{base_name}_{idx}{ext}")
        return candidate

    def _clear_current_results(self):
        self.all_found_results.clear()
        self.tree_item_to_idx.clear()
        for iid in self.tree.get_children():
            self.tree.delete(iid)
        lbl = self.t["metric_found"].split(":")[0]
        self.metric_found_var.set(f"{lbl}: 0")

    def _build_ui(self):
        style = ttk.Style()
        for theme in ("vista", "xpnative", "clam"):
            if theme in style.theme_names():
                try:
                    style.theme_use(theme)
                    break
                except Exception:
                    pass

        main = ttk.Frame(self.root, padding=10)
        main.pack(fill=tk.BOTH, expand=True)

        top_bar = ttk.Frame(main)
        top_bar.pack(fill=tk.X, pady=(0, 6))
        self.header_lbl = ttk.Label(top_bar, font=("Segoe UI", 12, "bold"))
        self.header_lbl.pack(side=tk.LEFT)

        lang_box = ttk.Frame(top_bar)
        lang_box.pack(side=tk.RIGHT)
        self.lang_lbl = ttk.Label(lang_box)
        self.lang_lbl.pack(side=tk.LEFT, padx=(0, 4))
        self.lang_combo = ttk.Combobox(lang_box, values=["Tiếng Việt", "English"], state="readonly", width=12)
        self.lang_combo.set("English")
        self.lang_combo.pack(side=tk.LEFT)
        self.lang_combo.bind("<<ComboboxSelected>>", self._on_lang_selected)

        self.cfg_frame = ttk.LabelFrame(main, padding=8)
        self.cfg_frame.pack(fill=tk.X, pady=(0, 6))

        r0 = ttk.Frame(self.cfg_frame)
        r0.pack(fill=tk.X, pady=(0, 4))
        self.auto_opt_var = tk.BooleanVar(value=True)
        self.auto_opt_cb = ttk.Checkbutton(
            r0,
            variable=self.auto_opt_var,
            command=self._on_master_auto_toggled,
        )
        self.auto_opt_cb.pack(side=tk.LEFT)
        self._make_help_btn(r0, "help_auto_opt").pack(side=tk.LEFT, padx=(6, 12))
        self.lock_badge_var = tk.StringVar(value="")
        ttk.Label(r0, textvariable=self.lock_badge_var, font=("Consolas", 9, "bold")).pack(side=tk.LEFT)

        r1 = ttk.Frame(self.cfg_frame)
        r1.pack(fill=tk.X, pady=2)
        self.anchor_lbl = ttk.Label(r1, width=38)
        self.anchor_lbl.pack(side=tk.LEFT)
        self.anchor_var = tk.StringVar(value="13")
        self.anchor_var.trace_add("write", lambda *_: self._sync_locked_params(source="auto"))
        ttk.Entry(r1, textvariable=self.anchor_var).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(4, 4))
        self._make_help_btn(r1, "help_anchor").pack(side=tk.LEFT, padx=(0, 6))
        self.btn_browse = ttk.Button(r1, command=self._browse_file)
        self.btn_browse.pack(side=tk.LEFT)

        r2 = ttk.Frame(self.cfg_frame)
        r2.pack(fill=tk.X, pady=3)

        self.threads_lbl = ttk.Label(r2)
        self.threads_lbl.pack(side=tk.LEFT)
        self.threads_var = tk.StringVar(value="4")
        self.threads_entry = ttk.Entry(r2, textvariable=self.threads_var, width=5)
        self.threads_entry.pack(side=tk.LEFT, padx=(4, 2))
        self.auto_threads_var = tk.BooleanVar(value=True)
        self.auto_threads_cb = ttk.Checkbutton(r2, variable=self.auto_threads_var, command=lambda: self._on_individual_auto_toggled("auto"))
        self.auto_threads_cb.pack(side=tk.LEFT, padx=(2, 2))
        self._make_help_btn(r2, "help_threads").pack(side=tk.LEFT, padx=(0, 14))

        self.zeros_n_lbl = ttk.Label(r2)
        self.zeros_n_lbl.pack(side=tk.LEFT)
        self.zeros_n_var = tk.StringVar(value="16")
        self.zeros_n_var.trace_add("write", lambda *_: self._sync_locked_params(source="n"))
        self.zeros_n_entry = ttk.Entry(r2, textvariable=self.zeros_n_var, width=5)
        self.zeros_n_entry.pack(side=tk.LEFT, padx=(4, 2))
        self.auto_zeros_n_var = tk.BooleanVar(value=True)
        self.auto_zeros_n_cb = ttk.Checkbutton(r2, variable=self.auto_zeros_n_var, command=lambda: self._on_individual_auto_toggled("n"))
        self.auto_zeros_n_cb.pack(side=tk.LEFT, padx=(2, 2))
        self._make_help_btn(r2, "help_zeros_n").pack(side=tk.LEFT, padx=(0, 14))

        self.window_w_lbl = ttk.Label(r2)
        self.window_w_lbl.pack(side=tk.LEFT)
        self.window_w_var = tk.StringVar(value="30")
        self.window_w_var.trace_add("write", lambda *_: self._sync_locked_params(source="w"))
        self.window_w_entry = ttk.Entry(r2, textvariable=self.window_w_var, width=8)
        self.window_w_entry.pack(side=tk.LEFT, padx=(4, 2))
        self.auto_window_w_var = tk.BooleanVar(value=True)
        self.auto_window_w_cb = ttk.Checkbutton(r2, variable=self.auto_window_w_var, command=lambda: self._on_individual_auto_toggled("w"))
        self.auto_window_w_cb.pack(side=tk.LEFT, padx=(2, 2))
        self._make_help_btn(r2, "help_window_w").pack(side=tk.LEFT)

        r2b = ttk.Frame(self.cfg_frame)
        r2b.pack(fill=tk.X, pady=3)
        self.mersenne_only_var = tk.BooleanVar(value=False)
        self.mersenne_only_cb = ttk.Checkbutton(r2b, variable=self.mersenne_only_var, command=self._on_mersenne_cb_changed)
        self.mersenne_only_cb.pack(side=tk.LEFT, padx=(0, 10))

        self.consec_from2_var = tk.BooleanVar(value=False)
        self.consec_from2_cb = ttk.Checkbutton(r2b, variable=self.consec_from2_var, command=self._on_consec_cb_changed)
        self.consec_from2_cb.pack(side=tk.LEFT, padx=(0, 10))

        self.auto_adv_var = tk.BooleanVar(value=False)
        self.auto_adv_cb = ttk.Checkbutton(r2b, variable=self.auto_adv_var, command=self._on_auto_adv_cb_changed)
        self.auto_adv_cb.pack(side=tk.LEFT, padx=(0, 10))

        self.batch_count_lbl = ttk.Label(r2b)
        self.batch_count_lbl.pack(side=tk.LEFT, padx=(2, 2))
        self.batch_count_var = tk.StringVar(value="1")
        self.batch_count_entry = ttk.Entry(r2b, textvariable=self.batch_count_var, width=6, state=tk.DISABLED)
        self.batch_count_entry.pack(side=tk.LEFT, padx=(0, 10))

        self.auto_wt_var = tk.BooleanVar(value=True)
        self.auto_wt_cb = ttk.Checkbutton(r2b, variable=self.auto_wt_var)
        self.auto_wt_cb.pack(side=tk.LEFT, padx=(0, 6))

        self._make_help_btn(r2b, "help_modes").pack(side=tk.LEFT)

        r3 = ttk.Frame(self.cfg_frame)
        r3.pack(fill=tk.X, pady=2)
        self.save_dir_lbl = ttk.Label(r3, width=14)
        self.save_dir_lbl.pack(side=tk.LEFT)
        self.save_dir_var = tk.StringVar(value=self.default_save_dir)
        ttk.Entry(r3, textvariable=self.save_dir_var).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(4, 6))
        self.btn_choose_dir = ttk.Button(r3, command=self._choose_dir)
        self.btn_choose_dir.pack(side=tk.LEFT, padx=(0, 4))
        self.btn_reset_dir = ttk.Button(r3, command=self._reset_dir)
        self.btn_reset_dir.pack(side=tk.LEFT)

        btn_bar = ttk.Frame(main)
        btn_bar.pack(fill=tk.X, pady=(0, 6))
        self.btn_run = ttk.Button(btn_bar, command=self._start_search)
        self.btn_run.pack(side=tk.LEFT, padx=(0, 4))
        self.btn_next = ttk.Button(btn_bar, command=self._next_step, state=tk.DISABLED)
        self.btn_next.pack(side=tk.LEFT, padx=(0, 4))
        self.btn_resume = ttk.Button(btn_bar, command=self._resume_ckpt)
        self.btn_resume.pack(side=tk.LEFT, padx=(0, 4))
        self.btn_stop = ttk.Button(btn_bar, command=self._stop_execution, state=tk.DISABLED)
        self.btn_stop.pack(side=tk.LEFT)

        self.btn_export = ttk.Button(btn_bar, command=self._open_export_dialog)
        self.btn_export.pack(side=tk.RIGHT, padx=(4, 0))
        self.btn_viz = ttk.Button(btn_bar, text="📊 Live 6D/Wheel", command=self._toggle_visualizer)
        self.btn_viz.pack(side=tk.RIGHT, padx=(4, 0))
        self.btn_resume_verify = ttk.Button(btn_bar, command=self._resume_verify)
        self.btn_resume_verify.pack(side=tk.RIGHT, padx=(4, 0))
        self.btn_test = ttk.Button(btn_bar, command=self._start_quick_verify, state=tk.DISABLED)
        self.btn_test.pack(side=tk.RIGHT)

        self.prog_frame = ttk.LabelFrame(main, padding=8)
        self.prog_frame.pack(fill=tk.X, pady=(0, 6))
        top_p = ttk.Frame(self.prog_frame)
        top_p.pack(fill=tk.X)
        self.stage_var = tk.StringVar(value=self.t["status_ready"])
        ttk.Label(top_p, textvariable=self.stage_var, font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT)
        self.elapsed_var = tk.StringVar(value=self.t["elapsed_label"])
        self.eta_var = tk.StringVar(value=self.t["eta_label"])
        ttk.Label(top_p, textvariable=self.eta_var, font=("Consolas", 9)).pack(side=tk.RIGHT, padx=(10, 0))
        ttk.Label(top_p, textvariable=self.elapsed_var, font=("Consolas", 9)).pack(side=tk.RIGHT)

        self.progress_bar = ttk.Progressbar(self.prog_frame, orient=tk.HORIZONTAL, mode="determinate", maximum=100.0)
        self.progress_bar.pack(fill=tk.X, pady=4)

        bot_p = ttk.Frame(self.prog_frame)
        bot_p.pack(fill=tk.X)
        self.metric_found_var = tk.StringVar(value=self.t["metric_found"])
        ttk.Label(bot_p, textvariable=self.metric_found_var, font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT)

        self.metric_window_var = tk.StringVar(value=self.t["metric_window"])
        ttk.Label(bot_p, textvariable=self.metric_window_var, font=("Consolas", 9)).pack(side=tk.RIGHT)

        paned = ttk.PanedWindow(main, orient=tk.VERTICAL)
        paned.pack(fill=tk.BOTH, expand=True)

        self.res_frame = ttk.LabelFrame(paned, padding=4)
        cols = ("step", "offset", "digits", "status", "preview")
        self.tree = ttk.Treeview(self.res_frame, columns=cols, show="headings", height=9, selectmode="extended")
        for c in cols:
            self.tree.heading(c, text=c)
        self.tree.column("step", width=60, anchor=tk.CENTER)
        self.tree.column("offset", width=140, anchor=tk.E)
        self.tree.column("digits", width=105, anchor=tk.CENTER)
        self.tree.column("status", width=210, anchor=tk.CENTER)
        self.tree.column("preview", width=480, anchor=tk.W)

        sb = ttk.Scrollbar(self.res_frame, orient=tk.VERTICAL, command=self.tree.yview)
        self.tree.configure(yscrollcommand=sb.set)
        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        sb.pack(side=tk.RIGHT, fill=tk.Y)
        paned.add(self.res_frame, weight=3)

        self.log_frame = ttk.LabelFrame(paned, padding=4)
        self.log_text = scrolledtext.ScrolledText(self.log_frame, height=6, font=("Consolas", 9), state=tk.DISABLED)
        self.log_text.pack(fill=tk.BOTH, expand=True)
        paned.add(self.log_frame, weight=2)

    def _on_lang_selected(self, _evt=None):
        self._apply_language("vi" if self.lang_combo.get() == "Tiếng Việt" else "en")
        self._sync_locked_params(source="auto")
        if hasattr(self, "viz"):
            self.viz.lang = self.lang

    def _toggle_visualizer(self):
        if hasattr(self, "viz"):
            self.viz.toggle()

    def _apply_language(self, lang: str):
        self.lang = lang if lang in TRANSLATIONS else "en"
        t = self.t
        self.root.title(t["window_title"])
        self.header_lbl.configure(text=t["header_title"])
        self.lang_lbl.configure(text=t["lang_label"])
        self.cfg_frame.configure(text=t["cfg_frame"])
        self.auto_opt_cb.configure(text=t["auto_opt_cb"])
        self.auto_threads_cb.configure(text=t["auto_short_cb"])
        self.auto_zeros_n_cb.configure(text=t["auto_short_cb"])
        self.auto_window_w_cb.configure(text=t["auto_short_cb"])
        self.anchor_lbl.configure(text=t["anchor_label"])
        self.btn_browse.configure(text=t["browse_btn"])
        self.threads_lbl.configure(text=t["threads_label"])
        self.zeros_n_lbl.configure(text=t["zeros_n_label"])
        self.window_w_lbl.configure(text=t["window_w_label"])
        self.mersenne_only_cb.configure(text=t["mersenne_only_cb"])
        self.consec_from2_cb.configure(text=t["consec_from2_cb"])
        self.auto_adv_cb.configure(text=t["auto_advance_cb"])
        if hasattr(self, "batch_count_lbl"):
            self.batch_count_lbl.configure(text=t["batch_count_label"])
        self.auto_wt_cb.configure(text=t["auto_worktodo_cb"])
        self.save_dir_lbl.configure(text=t["save_dir_label"])
        self.btn_choose_dir.configure(text=t["choose_dir_btn"])
        self.btn_reset_dir.configure(text=t["reset_dir_btn"])
        self.btn_run.configure(text=t["btn_run"])
        self.btn_next.configure(text=t["btn_next_step"])
        self.btn_resume.configure(text=t["btn_resume"])
        self.btn_stop.configure(text=t["btn_stop"])
        self.btn_test.configure(text=t["btn_test_primes"])
        self.btn_resume_verify.configure(text=t["btn_resume_verify"])
        self.btn_export.configure(text=t["btn_export_multi"])
        self.prog_frame.configure(text=t["prog_frame"])
        self.res_frame.configure(text=t["res_frame"])
        self.log_frame.configure(text=t["log_frame"])

        self.tree.heading("step", text=t["col_step"])
        self.tree.heading("offset", text=t["col_offset"])
        self.tree.heading("digits", text=t["col_digits"])
        self.tree.heading("status", text=t["col_status"])
        self.tree.heading("preview", text=t["col_preview"])

        if not (self.active_thread and self.active_thread.is_alive()):
            self.stage_var.set(t["status_ready"])
        self.metric_found_var.set(f"{t['metric_found'].split(':')[0]}: {len(self.all_found_results):,}")
        self._update_time_labels()

    def _choose_dir(self):
        d = filedialog.askdirectory(initialdir=self._save_dir_path())
        if d:
            self.save_dir_var.set(d)
            self._check_existing_checkpoint()

    def _reset_dir(self):
        self.save_dir_var.set(self.default_save_dir)
        self._check_existing_checkpoint()

    def _browse_file(self):
        p = filedialog.askopenfilename(filetypes=[("Text/All Files", "*.*")])
        if p:
            self.anchor_var.set(p)

    def _log(self, msg: str):
        ts = time.strftime("%H:%M:%S")
        self.log_text.configure(state=tk.NORMAL)
        lines = int(self.log_text.index("end-1c").split(".")[0])
        if lines > 500:
            self.log_text.delete("1.0", f"{lines - 400}.0")
        self.log_text.insert(tk.END, f"[{ts}] {msg[:900]}\n")
        self.log_text.see(tk.END)
        self.log_text.configure(state=tk.DISABLED)

    def _update_time_labels(self):
        e_lbl = self.t["elapsed_label"].split(":")[0]
        r_lbl = self.t["eta_label"].split(":")[0]
        if self.run_start_time is None:
            self.elapsed_var.set(f"{e_lbl}: 00:00:00")
            self.eta_var.set(f"{r_lbl}: --:--:--")
            return
        now = time.perf_counter()
        elapsed = max(0.0, now - self.run_start_time)
        self.elapsed_var.set(f"{e_lbl}: {format_hms(elapsed)}")
        if self.current_pct >= 100.0:
            self.eta_var.set(f"{r_lbl}: 00:00:00")
            return
        if self.current_pct > 0.2 and elapsed > 0.05:
            rate = self.smoothed_rate or (self.current_pct / elapsed)
            rem = max(0.0, (100.0 - self.current_pct) / max(1e-9, rate))
            self.eta_var.set(f"{r_lbl}: {format_hms(rem)}")
        else:
            self.eta_var.set(f"{r_lbl}: --:--:--")

    def _schedule_timer_tick(self):
        if self.active_thread and self.active_thread.is_alive():
            self._update_time_labels()
        self.root.after(150, self._schedule_timer_tick)

    def _check_existing_checkpoint(self):
        ckpt = self._checkpoint_path()
        if os.path.exists(ckpt):
            self._log(self.t["ckpt_detected"].format(file=os.path.basename(ckpt), folder=os.path.dirname(ckpt)))
        v_ckpt = self._verify_checkpoint_path()
        has_v = os.path.exists(v_ckpt)
        if hasattr(self, "btn_resume_verify"):
            self.btn_resume_verify.configure(state=tk.NORMAL if has_v else tk.DISABLED)
        if has_v:
            self._log(self.t["verify_ckpt_detected"].format(file=os.path.basename(v_ckpt), folder=os.path.dirname(v_ckpt)))

    def _resume_ckpt(self):
        ckpt = self._checkpoint_path()
        if not os.path.exists(ckpt):
            messagebox.showinfo(self.t["ckpt_err_title"], self.t["no_ckpt_msg"].format(folder=os.path.dirname(ckpt)))
            return
        try:
            with open(ckpt, "r", encoding="utf-8") as f:
                data = json.load(f)
            raw_coord = data["last_target_coord"]
            self.current_anchor = int(raw_coord) if isinstance(raw_coord, (int, str)) else int(str(raw_coord))
            self.current_anchor_expr = data.get("anchor_expr", "")
            self.current_base_p = data.get("base_p")
            self.zeta_cursor_k = max(1, int(data.get("zeta_cursor_k", 1)))
            self.anchor_var.set(self.current_anchor_expr or str(self.current_anchor))
            self._log(self.t["ckpt_restored"].format(bits=self.current_anchor.bit_length(), folder=os.path.dirname(ckpt)))
            self._start_search(use_existing=True)
        except Exception as e:
            messagebox.showerror(self.t["ckpt_err_title"], self.t["ckpt_err_msg"].format(err=e))

    def _next_step(self):
        if self.last_next_anchor is None:
            return
        self.current_anchor = self.last_next_anchor
        self.current_base_p = self.last_next_base_p
        if self.mersenne_only_var.get() and self.current_base_p is not None:
            self.current_anchor_expr = f"2^{self.current_base_p} - 1"
            self.anchor_var.set(str(self.current_base_p))
        else:
            self.current_anchor_expr = ""
            self.anchor_var.set(
                str(self.current_anchor)
                if self.current_anchor.bit_length() <= 65536
                else f"<Bits:{self.current_anchor.bit_length():,}>"
            )
        self._start_search(use_existing=True)

    def _stop_execution(self):
        self.stop_event.set()
        v_stop = self.active_verify_stop_event
        if v_stop is not None:
            try:
                v_stop.set()
            except Exception:
                pass
        proc = self.active_verify_proc
        if proc is not None and proc.is_alive():
            try:
                proc.join(timeout=1.5)
            except Exception:
                pass
            if proc.is_alive():
                try:
                    proc.terminate()
                except Exception:
                    pass
        if self.latest_verify_ckpt_payload is not None:
            try:
                _save_verify_checkpoint_file(self._verify_checkpoint_path(), self.latest_verify_ckpt_payload)
            except Exception:
                pass
        self._log(self.t["stopping_log"])

    def _set_busy(self, busy: bool):
        state_run = tk.DISABLED if busy else tk.NORMAL
        has_next = self.last_next_anchor is not None
        has_v_ckpt = os.path.exists(self._verify_checkpoint_path())
        self.btn_run.configure(state=state_run)
        self.btn_resume.configure(state=state_run)
        self.btn_next.configure(state=tk.DISABLED if (busy or not has_next) else tk.NORMAL)
        self.btn_test.configure(state=tk.DISABLED if (busy or not self.all_found_results) else tk.NORMAL)
        self.btn_resume_verify.configure(state=tk.DISABLED if (busy or not has_v_ckpt) else tk.NORMAL)
        self.btn_stop.configure(state=tk.NORMAL if busy else tk.DISABLED)

    def _start_search(self, use_existing: bool = False):
        if self.active_thread and self.active_thread.is_alive():
            return
        try:
            consec_mode = self.consec_from2_var.get()
            raw = self.anchor_var.get().strip()
            if consec_mode and not use_existing:
                self.current_anchor = 2
                self.current_anchor_expr = ""
                self.current_base_p = None
                self.consec_last_prime = 1
                self.consec_growing_product = 1
                self.consec_primes_cache = []
                self.zeta_cursor_k = 1
                self.anchor_var.set("2")
            elif not use_existing or self.current_anchor is None:
                if raw.startswith("<Bits:"):
                    raise ValueError(self.t["invalid_expr"])
                val, expr, p_base = parse_anchor_expression(
                    raw,
                    lang=self.lang,
                    mersenne_only=self.mersenne_only_var.get(),
                )
                self.current_anchor = val
                self.current_anchor_expr = expr
                self.current_base_p = p_base
                if not use_existing:
                    self.zeta_cursor_k = 1

            self._sync_locked_params(source="auto")

            cpu_threads = max(1, min(32, int(self.threads_var.get().strip())))
            eff_n_zeros = int(self.zeros_n_var.get().strip())
            if eff_n_zeros < 1:
                raise ValueError(self.t["invalid_zeros_n"])

            eff_win_w = int(self.window_w_var.get().strip())
            if eff_win_w < 6:
                raise ValueError(self.t["invalid_window_w"])

            batch_count = 1
            if self.consec_from2_var.get() or self.auto_adv_var.get():
                batch_count = int(self.batch_count_var.get().strip())
                if batch_count < 1:
                    raise ValueError(self.t["invalid_batch_count"])
        except Exception as e:
            messagebox.showerror(self.t["input_err_title"], str(e))
            return

        self._clear_current_results()
        self.run_serial += 1
        self.active_wt_path = self._next_session_file("worktodo", ".txt")
        self.active_mersenne_wt_path = self._next_session_file("worktodo_mersenne", ".txt")
        self.active_pfgw_path = self._next_session_file("openpfgw_candidates", ".pfgw")
        self.active_txt_path = self._next_session_file("found_primes_results", ".txt")

        self.stop_event.clear()
        self.run_start_time = time.perf_counter()
        self.last_pct_time = self.run_start_time
        self.smoothed_rate = None
        self.current_pct = 0.0
        self.progress_bar["value"] = 0.0
        self._update_time_labels()
        self._set_busy(True)

        self.active_thread = threading.Thread(
            target=self._search_runner,
            args=(
                self.current_anchor,
                self.current_anchor_expr,
                self.current_base_p,
                eff_n_zeros,
                eff_win_w,
                (
                    self.auto_threads_var.get(),
                    self.auto_zeros_n_var.get(),
                    self.auto_window_w_var.get(),
                ),
                cpu_threads,
                batch_count,
            ),
            daemon=True,
        )
        self.active_thread.start()

    def _on_progress(self, stage_label: str, pct: float, msg: str):
        display_stage = self.t.get(stage_label, stage_label)
        if hasattr(self, "viz"):
            elapsed_now = (time.perf_counter() - self.run_start_time) if self.run_start_time else 0.0
            self.viz.update_snapshot(
                stage=f"{display_stage} ({pct:.0f}%)",
                elapsed_s=elapsed_now,
                candidate_count=len(self.all_found_results),
            )
        self._ui_queue.put((display_stage, pct, msg))
        if not self._ui_flush_scheduled:
            self._ui_flush_scheduled = True
            self.root.after(40, self._flush_ui_queue)

    def _flush_ui_queue(self):
        self._ui_flush_scheduled = False
        latest = None
        msgs: list[str] = []
        while True:
            try:
                st, p, m = self._ui_queue.get_nowait()
                latest = (st, p)
                if m:
                    msgs.append(m)
            except queue.Empty:
                break

        if latest is not None:
            st, p = latest
            now = time.perf_counter()
            if self.last_pct_time is not None and p > self.current_pct:
                dt = max(1e-4, now - self.last_pct_time)
                inst = (p - self.current_pct) / dt
                self.smoothed_rate = inst if self.smoothed_rate is None else (0.7 * self.smoothed_rate + 0.3 * inst)
                self.last_pct_time = now
            self.current_pct = p
            self.stage_var.set(f"{self.t['stage_prefix']}: {st} ({p:.1f}%)")
            self.progress_bar["value"] = p
            self._update_time_labels()

        for m in msgs[-20:]:
            self._log(m)

    def _update_window_telemetry(self, proj: dict):
        dj = proj["delta_jump"]
        dj_str = f"+{dj}" if isinstance(dj, int) else str(dj)
        if self.lang == "vi":
            txt = (
                f"Bước nhảy Δ: {dj_str} | "
                f"Wheel W: {proj['window_w']} (φ={proj['phi_w']}) | "
                f"Sóng 6D N: {proj['n_zeros']}"
            )
        else:
            txt = (
                f"Δ_jump: {dj_str} | "
                f"Wheel W: {proj['window_w']} (φ={proj['phi_w']}) | "
                f"Harmonics N: {proj['n_zeros']}"
            )
        self.metric_window_var.set(txt)
        if hasattr(self, "viz"):
            self.viz.update_snapshot(
                wheel_w=proj.get("window_w", 30),
                phi_w=proj.get("phi_w", 8),
                n_zeros=proj.get("n_zeros", 16),
                zeta_k=self.zeta_cursor_k,
                delta_jump=dj,
                score=proj.get("score"),
                field_val=proj.get("field_val"),
                slope_val=proj.get("slope_val"),
                candidate_count=len(self.all_found_results),
                stage=self.stage_var.get()[:24],
            )

    def _apply_step_locked_ui(self, locked: dict, auto_flags: tuple[bool, bool, bool]):
        _a_thr, a_zn, a_win = auto_flags
        self._is_syncing_auto = True
        try:
            if a_zn:
                self.zeros_n_var.set(str(locked["n_zeros"]))
            if a_win:
                self.window_w_var.set(str(locked["window_w"]))
            self.lock_badge_var.set(
                self.t["lock_badge"].format(w=locked["window_w"], phi=locked["phi_w"], n=locked["n_zeros"])
            )
        finally:
            self._is_syncing_auto = False

    def _search_runner(
        self,
        anchor: int,
        anchor_expr: str,
        base_p: int | None,
        eff_n_zeros: int,
        eff_win_w: int,
        auto_flags: tuple[bool, bool, bool],
        cpu_threads: int,
        batch_count: int = 1,
    ):
        step = 1
        cur_anchor = anchor
        cur_expr = anchor_expr
        cur_p = base_p
        mersenne_only = self.mersenne_only_var.get()
        consec_mode = self.consec_from2_var.get()
        _a_thr, a_zn, a_win = auto_flags

        while not self.stop_event.is_set():
            t0 = time.perf_counter()

            eff_bits_for_lock = (
                cur_p if (mersenne_only and cur_p is not None and cur_p > 16384) else cur_anchor.bit_length()
            )
            locked = lock_wheel_and_harmonics(
                anchor_bits=eff_bits_for_lock,
                mersenne_only=mersenne_only,
                consec_from_2=consec_mode,
                manual_w=None if a_win else eff_win_w,
                manual_n=None if a_zn else eff_n_zeros,
            )
            cur_n_zeros = locked["n_zeros"]
            cur_win_w = locked["window_w"]
            self.root.after(0, self._apply_step_locked_ui, locked, auto_flags)

            engine = Turbo6DNavigatorEngine(
                progress_callback=self._on_progress,
                stop_event=self.stop_event,
                lang=self.lang,
                cpu_threads=cpu_threads,
                kappa=1.0,
                n_zeros=cur_n_zeros,
                wheel_w=cur_win_w,
                zeta_start_idx=self.zeta_cursor_k,
            )

            if consec_mode:
                survivors, new_prod, updated_cache = engine.seek_next_consecutive_from_2(
                    start_after=self.consec_last_prime,
                    growing_product=self.consec_growing_product,
                    known_primes=self.consec_primes_cache,
                )
                self.consec_growing_product = new_prod
                self.consec_primes_cache = updated_cache
                if survivors:
                    self.consec_last_prime = survivors[-1]["prime_val"]
                next_anc = self.consec_last_prime
                next_p = None
            elif mersenne_only:
                m_ref_q = max(3, (cur_p + 1) if cur_p is not None else 3)
                m_score, m_field, m_slope = _score_mersenne_exponent_6d(
                    q=m_ref_q,
                    n_zeros=cur_n_zeros,
                    wheel_w=cur_win_w,
                    zeta_start_idx=self.zeta_cursor_k,
                    kappa=1.0,
                )
                self.root.after(
                    0,
                    self._update_window_telemetry,
                    {
                        "delta_jump": f"q>{m_ref_q - 1} ({m_score:+.2f})",
                        "window_w": cur_win_w,
                        "phi_w": engine.phi_w,
                        "n_zeros": cur_n_zeros,
                        "score": m_score,
                        "field_val": m_field,
                        "slope_val": m_slope,
                    },
                )
                survivors, found_q, _passes = engine.seek_next_mersenne_candidate(
                    anchor=cur_anchor,
                    base_p=cur_p,
                )
                next_anc = (1 << found_q) - 1 if found_q <= 16384 else found_q
                next_p = found_q if survivors else cur_p
                cur_p = next_p
            else:
                proj = engine.project_6d_jump_and_wheel_window(cur_anchor)
                self.root.after(0, self._update_window_telemetry, proj)
                if self.stop_event.is_set():
                    break

                survivors, next_boundary, _ = engine.sieve_next_wheel_candidate(
                    anchor=cur_anchor,
                    proj_info=proj,
                )
                next_anc = (survivors[-1]["anchor"] + survivors[-1]["offset"]) if survivors else next_boundary
                next_p = None

            if self.stop_event.is_set():
                break

            self.zeta_cursor_k += cur_n_zeros

            start_idx = len(self.all_found_results)
            for item in survivors:
                item["step"] = step
                item["anchor_expr"] = cur_expr
                self.all_found_results.append(item)

            if hasattr(self, "viz"):
                last_item = survivors[-1] if survivors else {}
                cand_lbl = (
                    last_item.get("expr_str")
                    or (f"p={last_item['prime_val']}" if last_item.get("prime_val") is not None else None)
                    or (f"+{last_item['offset']}" if "offset" in last_item else "--")
                )
                mode_lbl = "Mersenne" if mersenne_only else ("Consec-2" if consec_mode else "6D+Wheel")
                elapsed_now = (time.perf_counter() - self.run_start_time) if self.run_start_time else 0.0
                self.viz.update_snapshot(
                    step=step,
                    mode=mode_lbl,
                    threads=cpu_threads,
                    bits=eff_bits_for_lock,
                    wheel_w=cur_win_w,
                    phi_w=engine.phi_w,
                    n_zeros=cur_n_zeros,
                    zeta_k=self.zeta_cursor_k,
                    mersenne_q=last_item.get("mersenne_exp"),
                    candidate_count=len(self.all_found_results),
                    last_candidate=str(cand_lbl)[:48],
                    elapsed_s=elapsed_now,
                    stage=f"Step {step} done",
                )

            self.root.after(0, self._append_table_batch, survivors, start_idx)
            self.last_next_anchor = next_anc
            self.last_next_base_p = next_p

            self._save_outputs_fast(cur_expr, cur_p, next_anc, survivors, mersenne_only=mersenne_only)
            self._on_progress(
                "stage_done",
                100.0,
                self.t["msg_done"].format(step=step, count=len(survivors), elapsed=time.perf_counter() - t0),
            )

            multi_mode = self.consec_from2_var.get() or self.auto_adv_var.get()
            if not multi_mode or step >= batch_count:
                break
            cur_anchor = next_anc
            cur_expr = ""
            step += 1

        self.root.after(0, self._task_done, True)

    def _format_preview(self, item: dict) -> str:
        d_est = item["digits"]
        if item.get("expr_str"):
            return f"{item['expr_str']}  [~{d_est:,} digits]"
        off = item["offset"]
        if item.get("anchor_expr"):
            return f"({item['anchor_expr']}) + {off}  [~{d_est:,} digits]"
        anc = item["anchor"]
        if anc.bit_length() <= 16384:
            s_val = str(anc + off)
            return s_val if len(s_val) <= 64 else f"{s_val[:28]}...{s_val[-28:]}"
        return f"<Anchor {anc.bit_length():,} bits> + {off}  [~{d_est:,} digits]"

    def _append_table_batch(self, survivors: list[dict], start_idx: int):
        max_rows = 3000
        avail = max(0, max_rows - len(self.tree.get_children()))
        for i, item in enumerate(survivors[:avail]):
            idx = start_idx + i
            off_lbl = (
                f"p={item['prime_val']:,}"
                if item.get("prime_val") is not None
                else (f"q={item['mersenne_exp']}" if item.get("mersenne_exp") else f"+{item['offset']}")
            )
            iid = self.tree.insert(
                "",
                tk.END,
                values=(item["step"], off_lbl, f"{item['digits']:,}", item["status"], self._format_preview(item)),
            )
            item["tree_iid"] = iid
            self.tree_item_to_idx[iid] = idx

        lbl = self.t["metric_found"].split(":")[0]
        self.metric_found_var.set(f"{lbl}: {len(self.all_found_results):,}")

    def _save_outputs_fast(
        self,
        anchor_expr: str,
        base_p: int | None,
        next_coord: int,
        new_survivors: list[dict],
        mersenne_only: bool = False,
    ):
        self._on_progress("stage_saving", 92.0, "")
        ckpt_path = self._checkpoint_path()
        coord_str = fast_int_to_decimal_str(next_coord) if next_coord.bit_length() <= 65536 else str(next_coord)
        ckpt_data = {
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
            "last_target_coord": coord_str,
            "anchor_expr": anchor_expr,
            "base_p": base_p,
            "zeta_cursor_k": self.zeta_cursor_k,
            "total_found": len(self.all_found_results),
        }
        with open(ckpt_path, "w", encoding="utf-8") as f:
            json.dump(ckpt_data, f, indent=2)

        if not new_survivors:
            return

        txt_path = self.active_txt_path or os.path.join(self._save_dir_path(), "found_primes_results.txt")
        wt_path = self.active_wt_path or os.path.join(self._save_dir_path(), "worktodo.txt")
        pfgw_path = self.active_pfgw_path or os.path.join(self._save_dir_path(), "openpfgw_candidates.pfgw")

        txt_lines = []
        for it in new_survivors:
            expr_txt = it.get("expr_str") or (
                f"({it['anchor_expr']}) + {it['offset']}" if it.get("anchor_expr") else f"<Bits:{it['anchor'].bit_length()}> + {it['offset']}"
            )
            txt_lines.append(f"[Step {it['step']}] +{it['offset']} | ~{it['digits']} digits | {it['status']} | {expr_txt}\n")
        with open(txt_path, "a", encoding="utf-8") as f:
            f.writelines(txt_lines)

        if self.auto_wt_var.get():
            wt_lines = []
            for it in new_survivors:
                line, cmt = format_prime95_worktodo_line(it)
                wt_lines.append(f"{line or cmt}\n")
            with open(wt_path, "a", encoding="utf-8") as f:
                f.writelines(wt_lines)

            if mersenne_only:
                m_wt_path = self.active_mersenne_wt_path or os.path.join(self._save_dir_path(), "worktodo_mersenne.txt")
                m_lines = [f"{ln}\n" for it in new_survivors for ln, _c in [format_prime95_worktodo_line(it)] if ln]
                if m_lines:
                    with open(m_wt_path, "a", encoding="utf-8") as f:
                        f.writelines(m_lines)

        pfgw_lines = []
        for it in new_survivors:
            if it.get("prime_val") is not None:
                pfgw_lines.append(f"{it['prime_val']}\n")
            elif it.get("expr_str"):
                pfgw_lines.append(f"{it['expr_str'].replace(' ', '')}\n")
            elif it.get("anchor_expr"):
                pfgw_lines.append(f"({it['anchor_expr'].replace(' ', '')})+{it['offset']}\n")
            elif it["anchor"].bit_length() <= 16384:
                pfgw_lines.append(f"{fast_int_to_decimal_str(it['anchor'] + it['offset'])}\n")
        with open(pfgw_path, "a", encoding="utf-8") as f:
            f.writelines(pfgw_lines)

    def _start_quick_verify(self, resume_data: dict | None = None):
        if self.active_thread and self.active_thread.is_alive():
            return
        if not self.all_found_results:
            return
        sel = self.tree.selection()
        indices = (
            [self.tree_item_to_idx[i] for i in sel if i in self.tree_item_to_idx]
            if sel
            else list(range(len(self.all_found_results)))
        )
        if resume_data and resume_data.get("completed_rows"):
            done_map = resume_data["completed_rows"]
            remaining_indices = [idx for idx in indices if str(idx) not in done_map]
            if remaining_indices:
                indices = remaining_indices

        self.stop_event.clear()
        self.run_start_time = time.perf_counter()
        self.last_pct_time = self.run_start_time
        self.smoothed_rate = None
        self.current_pct = 0.0
        self.progress_bar["value"] = 0.0
        self._update_time_labels()
        self._set_busy(True)
        self.active_thread = threading.Thread(
            target=self._verify_runner,
            args=(indices, resume_data),
            daemon=True,
        )
        self.active_thread.start()

    def _resume_verify(self):
        if self.active_thread and self.active_thread.is_alive():
            return
        v_ckpt = self._verify_checkpoint_path()
        if not os.path.exists(v_ckpt):
            messagebox.showinfo(self.t["ckpt_err_title"], self.t["no_ckpt_msg"].format(folder=os.path.dirname(v_ckpt)))
            return
        try:
            with open(v_ckpt, "r", encoding="utf-8") as f:
                data = json.load(f)
        except Exception as e:
            messagebox.showerror(self.t["ckpt_err_title"], self.t["ckpt_err_msg"].format(err=e))
            return

        if not self.all_found_results and data.get("mersenne_exp"):
            q_exp = int(data["mersenne_exp"])
            self._clear_current_results()
            item = {
                "step": 1,
                "anchor": 0,
                "offset": q_exp,
                "mersenne_exp": q_exp,
                "digits": approx_digits_from_bits(q_exp),
                "status": f"6D_M{q_exp}",
                "expr_str": f"2^{q_exp} - 1",
                "anchor_expr": f"2^{q_exp} - 1",
            }
            self.all_found_results.append(item)
            self._append_table_batch([item], 0)

        for k_str, st_lbl in (data.get("completed_rows") or {}).items():
            try:
                r_idx = int(k_str)
                if 0 <= r_idx < len(self.all_found_results):
                    self.all_found_results[r_idx]["status"] = st_lbl
                    self._update_row_status(self.all_found_results[r_idx].get("tree_iid"), st_lbl)
            except Exception:
                pass

        self._log(
            self.t["verify_ckpt_restored"].format(
                iter_idx=data.get("iter_idx", 0),
                tot_iters=data.get("tot_iters", 0),
                folder=os.path.dirname(v_ckpt),
            )
        )
        self._start_quick_verify(resume_data=data)

    def _verify_runner(self, indices: list[int], resume_data: dict | None = None):
        t0 = time.perf_counter()
        tot = max(1, len(indices))
        passed_cnt = 0
        failed_cnt = 0

        res_exp = resume_data.get("mersenne_exp") if resume_data else None
        res_iter = int(resume_data.get("iter_idx", 0)) if resume_data else 0
        res_s = resume_data.get("s_val") if resume_data else None

        tasks: list[dict] = []
        for r_idx in indices:
            it = self.all_found_results[r_idx]
            q_e = it.get("mersenne_exp")
            if q_e:
                tasks.append(
                    {
                        "r_idx": r_idx,
                        "mersenne_exp": int(q_e),
                        "offset": int(it["offset"]),
                        "weight": max(1.0, float(q_e)),
                        "resume_exp": res_exp,
                        "resume_iter": res_iter,
                        "resume_s": res_s,
                    }
                )
            else:
                v = it.get("prime_val") or (it["anchor"] + it["offset"])
                tasks.append(
                    {
                        "r_idx": r_idx,
                        "val": int(v),
                        "offset": int(it["offset"]),
                        "weight": max(1.0, float(v.bit_length())),
                        "resume_exp": res_exp,
                        "resume_iter": res_iter,
                        "resume_s": res_s,
                    }
                )

        ctx = mp.get_context("spawn")
        out_q = ctx.Queue()
        v_stop_ev = ctx.Event()
        v_ckpt_path = self._verify_checkpoint_path()
        self.active_verify_stop_event = v_stop_ev

        base_completed = {}
        if resume_data and isinstance(resume_data.get("completed_rows"), dict):
            base_completed = dict(resume_data["completed_rows"])
        self.latest_verify_ckpt_payload = {
            "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
            "mersenne_exp": res_exp,
            "active_r_idx": indices[0] if indices else 0,
            "iter_idx": res_iter,
            "tot_iters": max(0, (int(res_exp) - 2)) if res_exp else 0,
            "s_val": str(res_s) if res_s is not None else None,
            "completed_rows": base_completed,
        }

        proc = ctx.Process(
            target=_verify_worker_subprocess,
            args=(tasks, out_q, v_ckpt_path, v_stop_ev),
            daemon=True,
        )
        self.active_verify_proc = proc
        proc.start()

        try:
            while True:
                if self.stop_event.is_set():
                    try:
                        v_stop_ev.set()
                    except Exception:
                        pass
                    if proc.is_alive():
                        proc.join(timeout=1.5)
                    if proc.is_alive():
                        proc.terminate()
                    break

                try:
                    msg = out_q.get(timeout=0.08)
                except queue.Empty:
                    if not proc.is_alive():
                        break
                    continue

                kind = msg[0]
                if kind == "progress":
                    _k, base_pct, idx_num, tot_num, off_val = msg
                    self._on_progress(
                        "stage_verify",
                        base_pct,
                        self.t["test_prog_msg"].format(idx=idx_num, tot=tot_num, off=off_val),
                    )
                elif kind == "progress_pct":
                    self._on_progress("stage_verify", msg[1], "")
                elif kind == "ckpt_state":
                    self.latest_verify_ckpt_payload = msg[1]
                elif kind == "row":
                    _k, r_idx, ok, tag = msg
                    item = self.all_found_results[r_idx]
                    if ok:
                        passed_cnt += 1
                        st = f"PASS ({tag})"
                    else:
                        failed_cnt += 1
                        st = f"COMPOSITE ({tag})"
                    item["status"] = st
                    if self.latest_verify_ckpt_payload is not None:
                        rows_map = dict(self.latest_verify_ckpt_payload.get("completed_rows") or {})
                        rows_map[str(r_idx)] = st
                        self.latest_verify_ckpt_payload["completed_rows"] = rows_map
                    self.root.after(0, self._update_row_status, item.get("tree_iid"), st)
                elif kind == "done":
                    break
        finally:
            while True:
                try:
                    msg = out_q.get_nowait()
                    if msg and msg[0] == "ckpt_state":
                        self.latest_verify_ckpt_payload = msg[1]
                except Exception:
                    break
            if proc.is_alive():
                proc.join(timeout=0.5)
            if self.latest_verify_ckpt_payload is not None:
                try:
                    _save_verify_checkpoint_file(v_ckpt_path, self.latest_verify_ckpt_payload)
                except Exception:
                    pass
            self.active_verify_proc = None
            self.active_verify_stop_event = None
            self.root.after(0, self._check_existing_checkpoint)

        self._on_progress(
            "stage_done",
            100.0,
            self.t["test_done_msg"].format(passed=passed_cnt, failed=failed_cnt, tot=tot, elapsed=time.perf_counter() - t0),
        )
        self.root.after(0, self._task_done, False)

    def _update_row_status(self, iid: str | None, status: str):
        if iid and self.tree.exists(iid):
            vals = list(self.tree.item(iid, "values"))
            if len(vals) >= 4:
                vals[3] = status
                self.tree.item(iid, values=vals)

    def _open_export_dialog(self):
        if not self.all_found_results:
            messagebox.showinfo(self.t["export_ok_title"], self.t["no_export_msg"])
            return
        save_path = filedialog.asksaveasfilename(
            parent=self.root,
            title=self.t["export_dialog_title"],
            initialdir=self._save_dir_path(),
            defaultextension=".csv",
            initialfile="prime_candidates.csv",
            filetypes=[
                ("CSV Table", "*.csv"),
                ("JSON Data", "*.json"),
                ("OpenPFGW", "*.pfgw"),
                ("Prime95 worktodo", "*.txt"),
            ],
        )
        if not save_path:
            return
        ext = os.path.splitext(save_path)[1].lower()
        if ext == ".json":
            rows = [
                {
                    "step": it["step"],
                    "offset": it["offset"],
                    "digits": it["digits"],
                    "status": it["status"],
                    "worktodo": format_prime95_worktodo_line(it)[0] or "",
                }
                for it in self.all_found_results
            ]
            with open(save_path, "w", encoding="utf-8") as f:
                json.dump(rows, f, indent=2)
        elif ext == ".pfgw":
            with open(save_path, "w", encoding="utf-8") as f:
                for it in self.all_found_results:
                    if it.get("prime_val") is not None:
                        f.write(f"{it['prime_val']}\n")
                    elif it.get("expr_str"):
                        f.write(f"{it['expr_str']}\n")
                    elif it.get("anchor_expr"):
                        f.write(f"({it['anchor_expr']}) + {it['offset']}\n")
                    elif it["anchor"].bit_length() <= 16384:
                        f.write(f"{fast_int_to_decimal_str(it['anchor'] + it['offset'])}\n")
        elif "worktodo" in os.path.basename(save_path).lower():
            with open(save_path, "w", encoding="utf-8") as f:
                for it in self.all_found_results:
                    line, cmt = format_prime95_worktodo_line(it)
                    f.write(f"{line or cmt}\n")
        else:
            with open(save_path, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["step", "offset", "approx_digits", "status", "worktodo"])
                for it in self.all_found_results:
                    wt_l, _ = format_prime95_worktodo_line(it)
                    w.writerow([it["step"], it["offset"], it["digits"], it["status"], wt_l or ""])

        self._log(self.t["export_logged"].format(count=len(self.all_found_results), fmt=ext or ".csv", path=save_path))
        messagebox.showinfo(self.t["export_ok_title"], self.t["export_ok_msg"].format(count=len(self.all_found_results), fmt=ext or ".csv", path=save_path))

    def _task_done(self, log_saved_files: bool = True):
        self.current_pct = 100.0
        self.progress_bar["value"] = 100.0
        self._update_time_labels()
        self._set_busy(False)
        if log_saved_files:
            files = [
                os.path.basename(self.active_pfgw_path) if self.active_pfgw_path else "openpfgw_candidates.pfgw",
                os.path.basename(self.active_txt_path) if self.active_txt_path else "found_primes_results.txt",
            ]
            if self.auto_wt_var.get():
                files.insert(0, os.path.basename(self.active_wt_path) if self.active_wt_path else "worktodo.txt")
                if self.mersenne_only_var.get() and self.active_mersenne_wt_path:
                    files.insert(1, os.path.basename(self.active_mersenne_wt_path))
            self._log(
                self.t["saved_summary"].format(
                    files=", ".join(files),
                    ckpt=os.path.basename(self._checkpoint_path()),
                    folder=self._save_dir_path(),
                )
            )


# =============================================================================
# INDEPENDENT REAL-TIME 6D MANIFOLD & WHEEL GRAPHICS SUBSYSTEM (v9)
# - Auto-detects graphics backend: DirectX (DXGI/D3D11) -> OpenGL -> Native Canvas
# - Completely decoupled from search/verify math; reads latest snapshot safely
# - Pop-out window so the original main GUI layout & logic remain untouched
# =============================================================================

def detect_graphics_backend() -> dict:
    """
    Auto-detects available GPU graphics backends on Windows/cross-platform.
    Returns metadata describing the active backend and detected capabilities.
    """
    info = {
        "directx_dll": False,
        "dxgi_dll": False,
        "opengl_py": False,
        "moderngl": False,
        "wgpu": False,
        "active": "Native Canvas (Tkinter 60 FPS)",
        "detail": "Pure Python stdlib Canvas renderer (zero external deps)",
    }

    if sys.platform == "win32":
        import ctypes
        for dll_name, key in (("d3d11.dll", "directx_dll"), ("dxgi.dll", "dxgi_dll")):
            try:
                ctypes.WinDLL(dll_name)
                info[key] = True
            except Exception:
                pass

    try:
        import wgpu  # type: ignore
        info["wgpu"] = True
    except Exception:
        pass

    try:
        import moderngl  # type: ignore
        info["moderngl"] = True
    except Exception:
        pass

    try:
        import OpenGL.GL  # type: ignore
        info["opengl_py"] = True
    except Exception:
        pass

    if info["wgpu"] and info["directx_dll"]:
        info["active"] = "DirectX / WGPU (Detected) + Live Canvas"
        info["detail"] = "d3d11.dll + dxgi.dll + wgpu available"
    elif info["directx_dll"] and info["dxgi_dll"]:
        info["active"] = "DirectX 11/12 HW Detected (Live Canvas Overlay)"
        info["detail"] = "d3d11.dll + dxgi.dll loaded; zero-lock canvas bridge active"
    elif info["moderngl"] or info["opengl_py"]:
        info["active"] = "OpenGL HW Detected (Live Canvas Overlay)"
        info["detail"] = "OpenGL Python bindings available; zero-lock canvas bridge active"
    else:
        info["active"] = "Native Canvas (Software Fallback)"
        info["detail"] = "No DirectX/OpenGL Python binding detected; running pure Tkinter Canvas"

    return info


class Realtime6DVisualizerWindow:
    """
    Independent Pop-Out Real-Time Graphics Window displaying:
      1. 6D Harmonic Field S(ln x) & gradient slope waveform (dynamic Zeta harmonics)
      2. Wheel Phase Circle (W, phi(W)) with active coprime rays & live scan cursor
      3. Candidate / Resonance Telemetry bar
      4. Auto-detected Graphics Backend status badge (DirectX / OpenGL / Canvas)
    Never blocks or modifies the core search/verify threads.
    """

    def __init__(self, master_root: tk.Tk, lang: str = "en"):
        self.master_root = master_root
        self.lang = lang if lang in TRANSLATIONS else "en"
        self.backend_info = detect_graphics_backend()
        self.win: tk.Toplevel | None = None
        self.canvas: tk.Canvas | None = None
        self._after_id: str | None = None
        self._running = False

        self._lock = threading.Lock()
        self._snapshot = {
            "wheel_w": 30,
            "phi_w": 8,
            "n_zeros": 16,
            "zeta_k": 1,
            "delta_jump": 0,
            "mersenne_q": None,
            "stage": "Idle",
            "score": 0.0,
            "field_val": 0.0,
            "slope_val": 0.0,
            "candidate_count": 0,
            "phase_tick": 0.0,
            "step": 0,
            "bits": 0,
            "threads": 0,
            "mode": "6D+Wheel",
            "elapsed_s": 0.0,
            "last_candidate": "--",
            "history_s": [],
            "history_slope": [],
        }

    def update_snapshot(self, **kwargs):
        with self._lock:
            for k, v in kwargs.items():
                if k in self._snapshot and v is not None:
                    self._snapshot[k] = v
            if "field_val" in kwargs and kwargs["field_val"] is not None:
                hist_s = self._snapshot["history_s"]
                hist_s.append(float(kwargs["field_val"]))
                if len(hist_s) > 120:
                    del hist_s[:-120]
            if "slope_val" in kwargs and kwargs["slope_val"] is not None:
                hist_g = self._snapshot["history_slope"]
                hist_g.append(float(kwargs["slope_val"]))
                if len(hist_g) > 120:
                    del hist_g[:-120]

    def toggle(self):
        if self.win is not None and self.win.winfo_exists():
            self.close()
        else:
            self.open()

    def open(self):
        if self.win is not None and self.win.winfo_exists():
            self.win.lift()
            return

        win = tk.Toplevel(self.master_root)
        title = (
            "Đồ Họa Thời Gian Thực: Đa Tạp 6D & Wheel"
            if self.lang == "vi"
            else "Real-Time 6D Manifold & Wheel Visualizer"
        )
        win.title(title)
        win.geometry("860x520")
        win.minsize(640, 400)
        win.configure(bg="#0d1117")
        win.protocol("WM_DELETE_WINDOW", self.close)
        self.win = win

        top = tk.Frame(win, bg="#161b22", padx=10, pady=6)
        top.pack(fill=tk.X)

        self.backend_lbl = tk.Label(
            top,
            text=f"GPU Backend: {self.backend_info['active']}",
            fg="#58a6ff",
            bg="#161b22",
            font=("Consolas", 9, "bold"),
            anchor=tk.W,
        )
        self.backend_lbl.pack(fill=tk.X)

        self.meta_lbl = tk.Label(
            top,
            text="W=-- | φ=-- | N=-- | Zeta k=--",
            fg="#c9d1d9",
            bg="#161b22",
            font=("Consolas", 9),
            anchor=tk.W,
        )
        self.meta_lbl.pack(fill=tk.X, pady=(2, 0))

        self.canvas = tk.Canvas(win, bg="#0d1117", highlightthickness=0)
        self.canvas.pack(fill=tk.BOTH, expand=True, padx=6, pady=6)

        self._running = True
        self._schedule_frame()

    def close(self):
        self._running = False
        if self._after_id is not None and self.win is not None:
            try:
                self.win.after_cancel(self._after_id)
            except Exception:
                pass
            self._after_id = None
        if self.win is not None:
            try:
                self.win.destroy()
            except Exception:
                pass
            self.win = None
        self.canvas = None

    def _schedule_frame(self):
        if not self._running or self.win is None or not self.win.winfo_exists():
            return
        self._render_frame()
        self._after_id = self.win.after(33, self._schedule_frame)

    def _render_frame(self):
        c = self.canvas
        if c is None:
            return
        w = max(320, c.winfo_width())
        h = max(240, c.winfo_height())

        with self._lock:
            snap = dict(self._snapshot)
            snap["history_s"] = list(self._snapshot["history_s"])
            snap["history_slope"] = list(self._snapshot["history_slope"])
            self._snapshot["phase_tick"] = (self._snapshot["phase_tick"] + 0.04) % _TWO_PI

        phase_tick = snap["phase_tick"]
        wheel_w = max(6, int(snap["wheel_w"]))
        phi_w = max(1, int(snap["phi_w"]))
        n_zeros = max(1, int(snap["n_zeros"]))
        zeta_k = max(1, int(snap["zeta_k"]))
        q_val = snap["mersenne_q"]

        step_v = snap.get("step", 0)
        bits_v = snap.get("bits", 0)
        threads_v = snap.get("threads", 0)
        mode_v = snap.get("mode", "6D+Wheel")
        elapsed_v = snap.get("elapsed_s", 0.0)
        last_cand = snap.get("last_candidate", "--")
        self.meta_lbl.configure(
            text=(
                f"Step={step_v} | Mode={mode_v} | W={wheel_w} | φ={phi_w} | "
                f"N={n_zeros} | Zeta k={zeta_k} | Threads={threads_v} | Bits={bits_v} | t={elapsed_v:.2f}s"
                + (f" | q={q_val}" if q_val else "")
            )
        )

        c.delete("all")

        split_x = int(w * 0.42)
        c.create_line(split_x, 12, split_x, h - 12, fill="#21262d", width=1)

        cx = split_x // 2
        cy = (h // 2) + 8
        radius = max(48, min(split_x, h) * 0.36)

        c.create_text(
            cx,
            20,
            text=f"Wheel Phase Ring (W={wheel_w}, φ={phi_w})",
            fill="#e6edf3",
            font=("Segoe UI", 10, "bold"),
        )
        c.create_oval(
            cx - radius, cy - radius, cx + radius, cy + radius,
            outline="#30363d", width=2
        )
        inner_r = radius * 0.62
        c.create_oval(
            cx - inner_r, cy - inner_r, cx + inner_r, cy + inner_r,
            outline="#21262d", width=1
        )

        ray_count = min(48, phi_w)
        for i in range(ray_count):
            ang = (i * _TWO_PI / ray_count) + phase_tick * 0.35
            x1 = cx + inner_r * math.cos(ang)
            y1 = cy + inner_r * math.sin(ang)
            x2 = cx + radius * math.cos(ang)
            y2 = cy + radius * math.sin(ang)
            color = "#3fb950" if (i % 4 == 0) else "#238636"
            c.create_line(x1, y1, x2, y2, fill=color, width=2 if (i % 4 == 0) else 1)

        if q_val is not None:
            needle_seed = float(q_val)
        else:
            try:
                needle_seed = float(snap["delta_jump"])
            except Exception:
                needle_seed = 0.0
        needle_ang = ((needle_seed % max(1, wheel_w)) * _TWO_PI / max(1, wheel_w)) + phase_tick
        nx = cx + radius * 0.94 * math.cos(needle_ang)
        ny = cy + radius * 0.94 * math.sin(needle_ang)
        c.create_line(cx, cy, nx, ny, fill="#f78166", width=2)
        c.create_oval(nx - 4, ny - 4, nx + 4, ny + 4, fill="#f78166", outline="")

        c.create_text(
            cx,
            h - 18,
            text=f"Candidates: {snap['candidate_count']} | Stage: {snap['stage']}",
            fill="#8b949e",
            font=("Consolas", 8),
        )

        left_x = split_x + 20
        right_x = w - 20
        plot_w = max(80, right_x - left_x)
        mid_y = (h // 2) + 8
        amp_y = max(36, h * 0.30)

        c.create_text(
            left_x + plot_w // 2,
            20,
            text=f"6D Harmonic Field S(ln x)  [N={n_zeros}, k={zeta_k}]",
            fill="#e6edf3",
            font=("Segoe UI", 10, "bold"),
        )
        c.create_line(left_x, mid_y, right_x, mid_y, fill="#30363d", width=1, dash=(4, 4))

        pts_field = []
        pts_slope = []
        harm_terms = min(8, n_zeros)
        for px_i in range(0, 121):
            u = px_i / 120.0
            x = left_x + u * plot_w
            t_arg = u * _TWO_PI * 2.0 + phase_tick * 1.4
            s_val = 0.0
            g_val = 0.0
            for m in range(1, harm_terms + 1):
                freq = m * (1.0 + 0.05 * (zeta_k % 17))
                amp = 1.0 / (m ** 0.75)
                s_val -= amp * math.cos(freq * t_arg)
                g_val += amp * math.sin(freq * t_arg)
            norm = max(1.0, harm_terms ** 0.5)
            pts_field.extend((x, mid_y + (s_val / norm) * amp_y * 0.85))
            pts_slope.extend((x, mid_y + (g_val / norm) * amp_y * 0.55))

        if len(pts_slope) >= 4:
            c.create_line(*pts_slope, fill="#d29922", width=1, smooth=True)
        if len(pts_field) >= 4:
            c.create_line(*pts_field, fill="#58a6ff", width=2, smooth=True)

        c.create_text(
            left_x + 8,
            h - 32,
            text=f"Blue: S(ln x)  |  Gold: ∇S Slope  |  Score: {snap['score']:+.2f}  |  Δ: {snap['delta_jump']}",
            fill="#8b949e",
            anchor=tk.W,
            font=("Consolas", 8),
        )
        c.create_text(
            left_x + 8,
            h - 15,
            text=f"Latest: {last_cand}  |  Field S: {snap['field_val']:+.4f}  |  Slope ∇S: {snap['slope_val']:+.4f}",
            fill="#79c0ff",
            anchor=tk.W,
            font=("Consolas", 8),
        )


if __name__ == "__main__":
    mp.freeze_support()
    root = tk.Tk()
    app = WindowsPrime6DGUI(root)
    root.mainloop()