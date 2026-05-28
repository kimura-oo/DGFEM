# ============================================================
# p-Adaptive DG Animation (Skip & Better Legend)
# ============================================================
reset

# --- 設定: スキップ間隔 ---
# 何ステップごとに描画するかを指定します（値を大きくすると軽くなります）
skip_step = 100

# --- 出力設定 ---
set term gif animate delay 10 size 800,600 optimize
set output 'dg_solution_skip.gif'

# --- グラフのスタイル設定 ---
set grid
set xlabel "Position x" font "Arial,12"
set ylabel "Solution u" font "Arial,12"

# --- 凡例（レジェンド）の設定 ---
# 右上に枠付きで表示
set key top right box opaque font "Arial,10"
# 凡例の線の長さを調整
set key samplen 2

# --- 色と線の定義 ---
# p=1 用 (青色)
set linetype 1 lc rgb "#005AFF" lw 10
# p=2 用 (赤色)
set linetype 2 lc rgb "#FF4B00" lw 10
set linetype 3 lc rgb "#03AF7A" lw 10

# --- 軸の範囲設定 ---
set yrange [-2.5:2.5]
set xrange [0:6.29]  
set size ratio 0.6

# --- データファイルの統計情報を取得 ---
stats 'output_N25.dat' using 1:2 nooutput
N_blocks = STATS_blocks

# --- アニメーションループ ---
# skip_step 刻みでループを回します
do for [i=0:N_blocks-2:skip_step] {
    
    set title sprintf("p-Adaptive DG Solution (Time Step Index: %d)", i)
    
    # --- プロットコマンド ---
    # 1. NaN (Not a Number) をプロットして凡例用のダミーを作成 (lt 1)
    # 2. NaN をプロットして凡例用のダミーを作成 (lt 2)
    # 3. 実際のデータをプロット (notitle にして凡例重複を防ぐ)
    
    plot NaN with lines lt 1 lw 5title "p=1", \
         NaN with lines lt 2 lw 5 title "p=2", \
         NaN with lines lt 3 lw 5 title "p=3", \
         'output_N25.dat' index i using 1:(valid(3) ? $2 : 1/0):3 \
         with lines lc variable notitle
}

set output