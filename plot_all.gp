# Skrip Visualisasi Gnuplot
# Proyek Fisika Terapan (FISTER): Pemodelan & Instrumentasi Rem Cakram Hidraulik Ford F-750
# Jalankan dari direktori proyek utama:
#   gnuplot gnuplot/plot_all.gp

set terminal pngcairo size 1000,650 enhanced font 'Arial,12' lw 1.8
set grid lc rgb '#dddddd' lt 1
set key top right box opaque

# Pastikan direktori figures ada (di Linux/macOS/Git Bash atau buat manual di Windows)
# --- Grafik 1: Profil Kecepatan Ford F-750 pada Berbagai Kemiringan Jalan (P = 6.0 MPa) ---
set output 'figures/fig1_f750_velocity_grades.png'
set title 'Simulasi Penurunan Kecepatan Ford F-750 pada Jalan Menurun (P = 6,0 MPa)'
set xlabel 'Waktu t (s)'
set ylabel 'Kecepatan Kendaraan v (km/jam)'
set xrange [0:15]
set yrange [0:65]
plot 'data/f750_sim_grades.dat' using 1:2 with lines lc rgb '#1b9e77' lw 2.2 title 'Datar (0 deg)', \
     'data/f750_sim_grades.dat' using 1:4 with lines lc rgb '#d95f02' lw 2.2 title 'Menurun 5 deg (~8,7%)', \
     'data/f750_sim_grades.dat' using 1:6 with lines lc rgb '#7570b3' lw 2.2 title 'Menurun 8 deg (~14,1%)', \
     'data/f750_sim_grades.dat' using 1:8 with lines lc rgb '#e7298a' lw 2.2 title 'Menurun 12 deg (~21,3%)'

# --- Grafik 2: Jarak Pengereman Ford F-750 pada Berbagai Kemiringan Jalan ---
set output 'figures/fig2_f750_stopping_distance.png'
set title 'Jarak Tempuh Pengereman Ford F-750 pada Jalan Menurun (v_0 = 60 km/jam, P = 6,0 MPa)'
set xlabel 'Waktu t (s)'
set ylabel 'Jarak Tempuh s (m)'
set key top left box opaque
set xrange [0:15]
set yrange [0:*]
plot 'data/f750_sim_grades.dat' using 1:3 with lines lc rgb '#1b9e77' lw 2.2 title 'Datar (0 deg)', \
     'data/f750_sim_grades.dat' using 1:5 with lines lc rgb '#d95f02' lw 2.2 title 'Menurun 5 deg', \
     'data/f750_sim_grades.dat' using 1:7 with lines lc rgb '#7570b3' lw 2.2 title 'Menurun 8 deg', \
     'data/f750_sim_grades.dat' using 1:9 with lines lc rgb '#e7298a' lw 2.2 title 'Menurun 12 deg'

# --- Grafik 3: Perbandingan Kecepatan Sudut Prototipe Lab (Analitik, Simulasi RK4, Uji Sintetis) ---
set output 'figures/fig3_rig_omega_comparison.png'
set title 'Perbandingan Kecepatan Sudut Prototipe Lab (P_{set} = 3,5 bar)'
set xlabel 'Waktu t (s)'
set ylabel 'Kecepatan Sudut {/Symbol w} (rad/s)'
set key top right box opaque
set xrange [0:0.9]
set yrange [0:65]
plot 'data/rig_comparison.dat' using 1:2 with lines dt 2 lc rgb '#333333' lw 2.0 title 'Teori Analitik (T Konstan)', \
     'data/rig_comparison.dat' using 1:3 with lines lc rgb '#0072b2' lw 2.4 title 'Simulasi Numerik (RK4 + Transien)', \
     'data/rig_comparison.dat' using 1:4 with points pt 7 ps 0.9 lc rgb '#d55e00' title 'Data Uji Pipeline (Benchmark Sintetis)'

# --- Grafik 4: Torsi Pengereman vs Tekanan Hidraulik dengan Batang Ketidakpastian ---
set output 'figures/fig4_torque_vs_pressure_uncertainty.png'
set title 'Torsi Pengereman Prototipe Lab vs Tekanan Hidraulik (dengan Ketidakpastian u_c)'
set xlabel 'Tekanan Hidraulik P (bar)'
set ylabel 'Torsi Pengereman T_b (N.m)'
set key top left box opaque
set xrange [1.0:6.0]
set yrange [0:*]
plot 'data/rig_torque_pressure.dat' using 1:2:3 with yerrorbars pt 5 ps 1.0 lc rgb '#1b9e77' lw 1.8 title 'Teori (dengan u_{T,teori})', \
     'data/rig_torque_pressure.dat' using 1:4 with lines lc rgb '#0072b2' lw 2.2 title 'Simulasi Numerik RK4', \
     'data/rig_torque_pressure.dat' using 1:5:6 with yerrorbars pt 7 ps 1.0 lc rgb '#d55e00' lw 1.8 title 'Hasil Olahan Uji (dengan u_{T,uji})'
