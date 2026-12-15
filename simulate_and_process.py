"""
Pemodelan Matematis, Simulasi Numerik, Pengolahan Data, dan Analisis Ketidakpastian
Sistem Pengereman Cakram Hidraulik Kendaraan Angkut Berat (Studi Kasus: Ford F-750)
pada Kondisi Jalan Menurun & Prototipe Skala Laboratorium.

Catatan Penting:
- Bagian A melakukan simulasi numerik (RK4) untuk Ford F-750 skala penuh.
- Bagian B melakukan simulasi analitik dan numerik untuk prototipe cakram hidraulik skala lab.
- Bagian C mengolah data CSV dari Arduino (default menggunakan data benchmark sintetis
  `data/sample_experiment_synthetic.csv` untuk memverifikasi pipeline pengolahan data
  dan propagasi ketidakpastian sebelum data riil lab dikumpulkan).
"""

import csv
import math
import os
import numpy as np

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


# ==============================================================================
# 1. PARAMETER FISIS FORD F-750 (SKALA PENUH)
# ==============================================================================
class FordF750Params:
    g = 9.81                      # Percepatan gravitasi (m/s^2)
    m = 14061.0                   # Massa GVWR standar 31,000 lb (kg)
    R_w = 0.525                   # Jari-jari gulir ban 11R22.5 (m)
    I_w_total = 75.0              # Total momen inersia rotasi seluruh roda + rotor (kg.m^2)
    m_eff = m + I_w_total / (R_w ** 2)  # Massa efektif translasi + rotasi (kg)

    # Parameter Fluida Rem (DOT 3 / DOT 4 pada ~40 C)
    rho_fluid = 1040.0            # Massa jenis fluida rem (kg/m^3)
    mu_fluid = 0.0085             # Viskositas dinamik fluida rem (Pa.s)
    L_line_front = 1.8            # Panjang saluran hidraulik depan (m)
    L_line_rear = 4.6             # Panjang saluran hidraulik belakang (m)
    d_line = 0.00476              # Diameter dalam pipa rem 3/16 inci (m)
    delta_z = 0.80                # Beda ketinggian master silinder terhadap kaliper (m)
    tau_hyd = 0.12                # Konstanta waktu respons hidraulik (s)

    # Parameter Cakram & Kaliper Depan (2 roda, rotor 15 in = 381 mm)
    n_front_wheels = 2
    d_p_front = 0.064             # Diameter piston kaliper depan (m) - dual piston floating
    n_piston_front = 2            # Jumlah piston aktif per kaliper
    r_eff_front = 0.155           # Radius efektif gesekan kampas depan (m)

    # Parameter Cakram & Kaliper Belakang (2 hub ganda, rotor 16.5 in = 419 mm)
    n_rear_wheels = 2
    d_p_rear = 0.070              # Diameter piston kaliper belakang (m)
    n_piston_rear = 2             # Jumlah piston aktif per kaliper
    r_eff_rear = 0.172            # Radius efektif gesekan kampas belakang (m)

    mu_k_pad = 0.38               # Koefisien gesek kinetik kampas-cakram
    n_pads_per_caliper = 2        # 2 sisi kampas menjepit cakram (hukum III Newton)

    # Parameter Hambatan Jalan & Aerodinamika
    C_rr = 0.0075                 # Koefisien hambatan gulir ban truk pada aspal
    rho_air = 1.225               # Massa jenis udara (kg/m^3)
    C_d = 0.78                    # Koefisien drag truk medium-heavy duty
    A_front = 5.8                 # Luas penampang frontal kendaraan (m^2)


def hydraulic_line_loss_pa(Q_m3s, L_m, d_m, mu_f):
    """Kerugian tekanan aliran laminar Hagen-Poiseuille pada pipa saluran rem."""
    return (128.0 * mu_f * L_m * Q_m3s) / (math.pi * (d_m ** 4))


def f750_braking_torque_total(P_master_pa, Q_transient=0.0):
    """
    Menghitung torsi pengereman total (N.m) dari tekanan master silinder (Pa)
    dengan mempertimbangkan head hidrostatik dan rugi viskos aliran transien.
    """
    p = FordF750Params
    P_hydrostatic = p.rho_fluid * p.g * p.delta_z

    dP_loss_f = hydraulic_line_loss_pa(Q_transient, p.L_line_front, p.d_line, p.mu_fluid)
    dP_loss_r = hydraulic_line_loss_pa(Q_transient, p.L_line_rear, p.d_line, p.mu_fluid)

    P_cal_f = max(0.0, P_master_pa + P_hydrostatic - dP_loss_f)
    P_cal_r = max(0.0, P_master_pa + P_hydrostatic - dP_loss_r)

    A_p_f = p.n_piston_front * (math.pi * (p.d_p_front ** 2) / 4.0)
    A_p_r = p.n_piston_rear * (math.pi * (p.d_p_rear ** 2) / 4.0)

    F_clamp_f = P_cal_f * A_p_f
    F_clamp_r = P_cal_r * A_p_r

    T_f = p.n_front_wheels * p.n_pads_per_caliper * p.mu_k_pad * F_clamp_f * p.r_eff_front
    T_r = p.n_rear_wheels * p.n_pads_per_caliper * p.mu_k_pad * F_clamp_r * p.r_eff_rear

    return T_f + T_r, P_cal_f, P_cal_r


def simulate_f750_downhill(v0_ms, theta_deg, P_target_pa, t_max=25.0, dt=0.02):
    """
    Integrasi numerik RK4 persamaan gerak truk Ford F-750 menuruni jalan miring theta_deg.
    State: (s, v) -> posisi (m) dan kecepatan linier (m/s).
    """
    p = FordF750Params
    theta = math.radians(theta_deg)
    F_grav = p.m * p.g * math.sin(theta)
    F_roll = p.C_rr * p.m * p.g * math.cos(theta)

    def deriv(t, state):
        _, v = state
        if v <= 0.0:
            return (0.0, 0.0)
        P_t = P_target_pa * (1.0 - math.exp(-t / p.tau_hyd))
        # Laju aliran transien kecil saat penekanan awal kaliper
        Q_t = (1.5e-5) * math.exp(-t / p.tau_hyd)
        T_b, _, _ = f750_braking_torque_total(P_t, Q_t)
        F_brake = T_b / p.R_w
        F_aero = 0.5 * p.rho_air * p.C_d * p.A_front * (v ** 2)
        F_net = F_grav - F_roll - F_aero - F_brake
        a = F_net / p.m_eff
        return (v, a)

    t_list, s_list, v_list, omega_list = [], [], [], []
    t, s, v = 0.0, 0.0, v0_ms
    n_steps = int(t_max / dt)

    for _ in range(n_steps + 1):
        t_list.append(t)
        s_list.append(s)
        v_list.append(v)
        omega_list.append(v / p.R_w)

        if v <= 0.0:
            v = 0.0
            continue

        k1 = deriv(t, (s, v))
        k2 = deriv(t + 0.5 * dt, (s + 0.5 * dt * k1[0], max(0.0, v + 0.5 * dt * k1[1])))
        k3 = deriv(t + 0.5 * dt, (s + 0.5 * dt * k2[0], max(0.0, v + 0.5 * dt * k2[1])))
        k4 = deriv(t + dt, (s + dt * k3[0], max(0.0, v + dt * k3[1])))

        s_next = s + (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v_next = v + (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])

        if v_next <= 0.0:
            v_next = 0.0
        s, v = s_next, v_next
        t += dt

    return np.array(t_list), np.array(s_list), np.array(v_list), np.array(omega_list)


# ==============================================================================
# 2. PARAMETER PROTOTIPE SKALA LABORATORIUM & SIMULASI
# ==============================================================================
class LabRigParams:
    I_rig = 0.0750          # Momen inersia total flywheel + poros (kg.m^2)
    u_I_rig = 0.0015        # Ketidakpastian baku I_rig (kg.m^2)

    d_p = 0.0254            # Diameter piston kaliper lab 1 inci (m)
    u_d_p = 0.0001          # Ketidakpastian mikrometer/jangka sorong (m)

    r_eff = 0.0950          # Jari-jari efektif cakram lab (m)
    u_r_eff = 0.0005        # Ketidakpastian r_eff (m)

    mu_k = 0.360            # Koefisien gesek kampas-cakram lab
    u_mu_k = 0.015          # Ketidakpastian koefisien gesek

    n_pads = 2              # 2 kampas menjepit cakram
    T_bearing = 0.080       # Torsi gesek statis/Coulomb bantalan (N.m)
    b_viscous = 0.0045      # Koefisien redaman viskos bantalan (N.m.s/rad)
    tau_hyd = 0.080         # Konstanta waktu hidraulik lab (s)

    # Parameter Ketidakpastian Sensor Arduino
    P_max_bar = 12.0        # Kapasitas sensor 0-12 bar
    u_P_sensor_bar = 0.06   # Akurasi sensor (0.5% FS = 0.06 bar)
    adc_bits = 10
    ppr = 600               # Resolusi encoder (pulsa per putaran)
    dt_sample = 0.02        # Periode sampling 20 ms (50 Hz)


def rig_theoretical_torque(P_bar):
    """Torsi pengereman teoritis prototipe lab (N.m) dari tekanan (bar)."""
    r = LabRigParams
    P_pa = P_bar * 1e5
    A_p = math.pi * (r.d_p ** 2) / 4.0
    F_clamp = P_pa * A_p
    return r.n_pads * r.mu_k * F_clamp * r.r_eff


def rig_analytical_omega(t_arr, omega0, P_bar):
    """Solusi analitik tertutup (torsi konstan tanpa redaman viskos)."""
    r = LabRigParams
    T_tot = rig_theoretical_torque(P_bar) + r.T_bearing
    alpha = T_tot / r.I_rig
    return np.maximum(0.0, omega0 - alpha * t_arr)


def rig_numerical_omega(t_arr, omega0, P_bar):
    """Simulasi numerik RK4 prototipe lab dengan ramp-up hidraulik & redaman bantalan."""
    r = LabRigParams
    dt = t_arr[1] - t_arr[0]
    omega = omega0
    out = np.zeros_like(t_arr)

    def domega_dt(t, w):
        if w <= 0.0:
            return 0.0
        P_t = P_bar * (1.0 - math.exp(-t / r.tau_hyd))
        T_b = rig_theoretical_torque(P_t)
        return -(T_b + r.T_bearing + r.b_viscous * w) / r.I_rig

    for i, t in enumerate(t_arr):
        out[i] = omega
        if omega <= 0.0:
            omega = 0.0
            continue
        k1 = domega_dt(t, omega)
        k2 = domega_dt(t + 0.5 * dt, max(0.0, omega + 0.5 * dt * k1))
        k3 = domega_dt(t + 0.5 * dt, max(0.0, omega + 0.5 * dt * k2))
        k4 = domega_dt(t + dt, max(0.0, omega + dt * k3))
        omega = max(0.0, omega + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4))
    return out


# ==============================================================================
# 3. GENERATOR DATA BENCHMARK SINTETIS & PIPELINE PENGOLAHAN DATA + GUM
# ==============================================================================
def generate_synthetic_benchmark_csv(filepath, omega0=60.0, P_set_bar=3.5, t_end=1.20):
    """
    Membuat berkas CSV uji sintetis (format identik keluaran Serial Arduino)
    untuk memverifikasi alur pengolahan data Python dan Gnuplot sebelum
    pengambilan data fisik di laboratorium.
    """
    rng = np.random.default_rng(42)
    r = LabRigParams
    t_arr = np.arange(0.0, t_end + 1e-9, r.dt_sample)
    omega_true = rig_numerical_omega(t_arr, omega0, P_set_bar)

    # Simulasi pengukuran sensor dengan derau & kuantisasi realistis
    # Faktor deviasi sistematis kecil (~2.5% pada mu_k) untuk uji validasi
    P_meas = P_set_bar * (1.0 - np.exp(-t_arr / r.tau_hyd)) + rng.normal(0.0, 0.04, size=t_arr.shape)
    P_meas = np.clip(P_meas, 0.0, r.P_max_bar)
    # Kuantisasi ADC 10-bit (rentang 0.5-4.5V => ~819 step)
    P_step = r.P_max_bar / 819.0
    P_meas = np.round(P_meas / P_step) * P_step

    cum_angle = np.zeros_like(t_arr)
    for i in range(1, len(t_arr)):
        cum_angle[i] = cum_angle[i - 1] + 0.5 * (omega_true[i] + omega_true[i - 1]) * r.dt_sample

    # Kuantisasi pulsa rotary encoder 600 PPR + jitter kecil
    pulses = np.round((cum_angle / (2.0 * math.pi)) * r.ppr).astype(int)
    omega_meas = np.zeros_like(t_arr)
    omega_meas[0] = omega0
    for i in range(1, len(t_arr)):
        dp = pulses[i] - pulses[i - 1]
        omega_meas[i] = (dp / r.ppr) * (2.0 * math.pi) / r.dt_sample

    with open(filepath, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["t_s", "P_bar", "pulses", "omega_rad_s"])
        for t, p_val, pls, w_val in zip(t_arr, P_meas, pulses, omega_meas):
            writer.writerow([f"{t:.4f}", f"{p_val:.4f}", int(pls), f"{w_val:.4f}"])


def load_arduino_csv(filepath):
    t_list, p_list, pls_list, w_list = [], [], [], []
    with open(filepath, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            t_list.append(float(row["t_s"]))
            p_list.append(float(row["P_bar"]))
            pls_list.append(int(row["pulses"]))
            w_list.append(float(row["omega_rad_s"]))
    return np.array(t_list), np.array(p_list), np.array(pls_list), np.array(w_list)


def uncertainty_torque_theory(P_bar, u_P_bar):
    """
    Propagasi ketidakpastian baku gabungan (GUM) untuk torsi teoritis:
    T_b = n_pads * mu_k * (P * 1e5 * pi * d_p^2 / 4) * r_eff
    """
    r = LabRigParams
    P_pa = P_bar * 1e5
    u_P_pa = u_P_bar * 1e5
    A_p = math.pi * (r.d_p ** 2) / 4.0

    dT_dP = r.n_pads * r.mu_k * A_p * r.r_eff
    dT_dmu = r.n_pads * P_pa * A_p * r.r_eff
    dT_dr = r.n_pads * r.mu_k * P_pa * A_p
    dT_ddp = r.n_pads * r.mu_k * P_pa * (math.pi * r.d_p / 2.0) * r.r_eff

    u_T = math.sqrt(
        (dT_dP * u_P_pa) ** 2
        + (dT_dmu * r.u_mu_k) ** 2
        + (dT_dr * r.u_r_eff) ** 2
        + (dT_ddp * r.u_d_p) ** 2
    )
    return u_T


def main():
    # --- A. Simulasi Ford F-750 pada Berbagai Kemiringan Jalan (P = 60 bar = 6 MPa) ---
    v0_kmh = 60.0
    v0_ms = v0_kmh / 3.6
    grades_deg = [0.0, 5.0, 8.0, 12.0]

    f750_grades_path = os.path.join(DATA_DIR, "f750_sim_grades.dat")
    results_grades = {}
    for th in grades_deg:
        t, s, v, w = simulate_f750_downhill(v0_ms, th, P_target_pa=6.0e6, t_max=15.0, dt=0.05)
        results_grades[th] = (t, s, v, w)

    # Tulis dalam format multi-kolom untuk Gnuplot
    t_ref = results_grades[0.0][0]
    with open(f750_grades_path, "w", encoding="utf-8") as f:
        f.write("# t_s  v0_kmh s0_m  v5_kmh s5_m  v8_kmh s8_m  v12_kmh s12_m\n")
        for i in range(len(t_ref)):
            row_vals = [f"{t_ref[i]:8.3f}"]
            for th in grades_deg:
                v_kmh = results_grades[th][2][i] * 3.6
                s_m = results_grades[th][1][i]
                row_vals.append(f"{v_kmh:8.3f} {s_m:8.3f}")
            f.write(" ".join(row_vals) + "\n")

    # --- B. Simulasi Ford F-750 pada Kemiringan 8 deg untuk Variasi Tekanan ---
    pressures_mpa = [2.0, 4.0, 6.0, 8.0, 10.0]
    f750_press_path = os.path.join(DATA_DIR, "f750_sim_pressures.dat")
    with open(f750_press_path, "w", encoding="utf-8") as f:
        f.write("# P_MPa  T_total_Nm  F_brake_N  stop_time_s  stop_dist_m  status\n")
        for p_mpa in pressures_mpa:
            T_tot, _, _ = f750_braking_torque_total(p_mpa * 1e6, 0.0)
            F_b = T_tot / FordF750Params.R_w
            t, s, v, _ = simulate_f750_downhill(v0_ms, 8.0, P_target_pa=p_mpa * 1e6, t_max=40.0, dt=0.02)
            idx_stop = np.where(v <= 0.05)[0]
            if len(idx_stop) > 0:
                k = idx_stop[0]
                t_stop, s_stop, status = t[k], s[k], "Berhenti"
            else:
                t_stop, s_stop, status = float("nan"), float("nan"), "Runaway"
            f.write(f"{p_mpa:6.2f} {T_tot:10.2f} {F_b:10.2f} {t_stop:10.3f} {s_stop:10.3f} # {status}\n")

    # --- C. Verifikasi Pipeline Eksperimen Skala Lab (Menggunakan Benchmark Sintetis) ---
    csv_path = os.path.join(DATA_DIR, "sample_experiment_synthetic.csv")
    generate_synthetic_benchmark_csv(csv_path, omega0=60.0, P_set_bar=3.5, t_end=0.90)

    t_exp, P_exp, _, w_exp = load_arduino_csv(csv_path)
    w_ana = rig_analytical_omega(t_exp, omega0=60.0, P_bar=3.5)
    w_num = rig_numerical_omega(t_exp, omega0=60.0, P_bar=3.5)

    # Simpan perbandingan omega(t) teori vs simulasi vs uji sintetis
    rig_comp_path = os.path.join(DATA_DIR, "rig_comparison.dat")
    with open(rig_comp_path, "w", encoding="utf-8") as f:
        f.write("# t_s  omega_analitik  omega_simulasi_RK4  omega_uji_sintetis  P_bar\n")
        for ti, wa, wn, we, pe in zip(t_exp, w_ana, w_num, w_exp, P_exp):
            f.write(f"{ti:7.3f} {wa:10.4f} {wn:10.4f} {we:10.4f} {pe:8.4f}\n")

    # Regresi linier pada zona steady pressure (t >= 0.16 s hingga sebelum berhenti)
    mask = (t_exp >= 0.16) & (w_exp > 2.0)
    slope, intercept = np.polyfit(t_exp[mask], w_exp[mask], 1)
    alpha_exp = -slope
    # Ketidakpastian slope (Tipe A) dari residual regresi
    residuals = w_exp[mask] - (slope * t_exp[mask] + intercept)
    n_pts = np.sum(mask)
    s_yx = math.sqrt(np.sum(residuals ** 2) / (n_pts - 2))
    s_xx = np.sum((t_exp[mask] - np.mean(t_exp[mask])) ** 2)
    u_alpha_A = s_yx / math.sqrt(s_xx)

    # Torsi eksperimen (dikurangi gesekan rata-rata bantalan)
    w_mean = float(np.mean(w_exp[mask]))
    T_loss_mean = LabRigParams.T_bearing + LabRigParams.b_viscous * w_mean
    T_exp = LabRigParams.I_rig * alpha_exp - T_loss_mean
    u_T_exp = math.sqrt(
        (LabRigParams.I_rig * u_alpha_A) ** 2
        + (alpha_exp * LabRigParams.u_I_rig) ** 2
    )

    P_steady_mean = float(np.mean(P_exp[mask]))
    P_steady_std = float(np.std(P_exp[mask], ddof=1))
    u_P_quant = (LabRigParams.P_max_bar / 819.0) / (2.0 * math.sqrt(3.0))
    u_P_comb = math.sqrt((P_steady_std / math.sqrt(n_pts)) ** 2 + LabRigParams.u_P_sensor_bar ** 2 + u_P_quant ** 2)

    T_theo = rig_theoretical_torque(P_steady_mean)
    u_T_theo = uncertainty_torque_theory(P_steady_mean, u_P_comb)

    rmse_num = math.sqrt(np.mean((w_exp[mask] - w_num[mask]) ** 2))
    rmse_ana = math.sqrt(np.mean((w_exp[mask] - w_ana[mask]) ** 2))
    rel_err_T = abs(T_exp - T_theo) / T_theo * 100.0

    # Variasi tekanan lab (1.5 - 5.5 bar) untuk kurva Torsi vs Tekanan + Errorbar
    rig_tp_path = os.path.join(DATA_DIR, "rig_torque_pressure.dat")
    rng_tp = np.random.default_rng(101)
    with open(rig_tp_path, "w", encoding="utf-8") as f:
        f.write("# P_bar  T_teori_Nm  u_T_teori_Nm  T_simulasi_Nm  T_uji_sintetis_Nm  u_T_uji_Nm\n")
        for p_bar in [1.5, 2.5, 3.5, 4.5, 5.5]:
            t_th = rig_theoretical_torque(p_bar)
            u_p_tot = math.sqrt(LabRigParams.u_P_sensor_bar ** 2 + u_P_quant ** 2)
            u_th = uncertainty_torque_theory(p_bar, u_p_tot)

            # Hitung torsi efektif dari simulasi RK4 pada daerah steady
            t_grid = np.arange(0.0, 1.5, 0.02)
            w_sim = rig_numerical_omega(t_grid, 60.0, p_bar)
            m_sim = (t_grid >= 0.16) & (w_sim > 2.0)
            sl_sim, _ = np.polyfit(t_grid[m_sim], w_sim[m_sim], 1)
            T_sim = LabRigParams.I_rig * (-sl_sim) - (LabRigParams.T_bearing + LabRigParams.b_viscous * np.mean(w_sim[m_sim]))

            # Uji sintetis untuk variasi tekanan
            tmp_csv = os.path.join(DATA_DIR, "_tmp.csv")
            generate_synthetic_benchmark_csv(tmp_csv, omega0=60.0, P_set_bar=p_bar, t_end=1.40)
            te, pe, _, we = load_arduino_csv(tmp_csv)
            ms = (te >= 0.16) & (we > 2.0)
            sl_e, ic_e = np.polyfit(te[ms], we[ms], 1)
            res_e = we[ms] - (sl_e * te[ms] + ic_e)
            s_yx_e = math.sqrt(np.sum(res_e ** 2) / (np.sum(ms) - 2))
            u_al_e = s_yx_e / math.sqrt(np.sum((te[ms] - np.mean(te[ms])) ** 2))
            T_e = LabRigParams.I_rig * (-sl_e) - (LabRigParams.T_bearing + LabRigParams.b_viscous * np.mean(we[ms]))
            u_T_e = math.sqrt((LabRigParams.I_rig * u_al_e) ** 2 + ((-sl_e) * LabRigParams.u_I_rig) ** 2)
            f.write(f"{p_bar:6.2f} {t_th:10.4f} {u_th:10.4f} {T_sim:10.4f} {T_e:10.4f} {u_T_e:10.4f}\n")
        if os.path.exists(os.path.join(DATA_DIR, "_tmp.csv")):
            os.remove(os.path.join(DATA_DIR, "_tmp.csv"))

    # --- D. Simpan Ringkasan Hasil Terverifikasi ---
    summary_path = os.path.join(DATA_DIR, "analysis_summary.txt")
    with open(summary_path, "w", encoding="utf-8") as f:
        f.write("=== RINGKASAN SIMULASI FORD F-750 (v0 = 60 km/h, P = 6.0 MPa) ===\n")
        T_6, Pcf, Pcr = f750_braking_torque_total(6.0e6, 0.0)
        f.write(f"Torsi total P=6 MPa: {T_6:.2f} N.m | Gaya rem total: {T_6/FordF750Params.R_w:.2f} N\n")
        for th in grades_deg:
            t, s, v, _ = results_grades[th]
            idx = np.where(v <= 0.05)[0]
            if len(idx) > 0:
                k = idx[0]
                f.write(f"Kemiringan {th:4.1f} deg: t_henti = {t[k]:.2f} s, s_henti = {s[k]:.2f} m\n")
            else:
                f.write(f"Kemiringan {th:4.1f} deg: v_akhir(15s) = {v[-1]*3.6:.2f} km/h, s = {s[-1]:.2f} m\n")

        f.write("\n=== RINGKASAN VERIFIKASI PROTOTIPE LAB (P_set = 3.5 bar, Uji Sintetis) ===\n")
        f.write(f"Tekanan rata-rata steady: {P_steady_mean:.4f} +/- {u_P_comb:.4f} bar\n")
        f.write(f"Perlambatan sudut regresi: {alpha_exp:.4f} +/- {u_alpha_A:.4f} rad/s^2\n")
        f.write(f"Torsi teoritis (P_mean): {T_theo:.4f} +/- {u_T_theo:.4f} N.m\n")
        f.write(f"Torsi hasil olahan uji : {T_exp:.4f} +/- {u_T_exp:.4f} N.m\n")
        f.write(f"Deviasi relatif torsi  : {rel_err_T:.2f} %\n")
        f.write(f"RMSE omega (RK4 vs Uji): {rmse_num:.4f} rad/s\n")
        f.write(f"RMSE omega (Ana vs Uji): {rmse_ana:.4f} rad/s\n")

    print(open(summary_path, encoding="utf-8").read())


if __name__ == "__main__":
    main()
