# 航空工学モデル・数式・適用範囲

現行の物理モデルを説明する。個々のAPI引数・戻り値はコードのdocstringも参照する。公式ソルバー・ファイル規約は [component_forces.md](component_forces.md)、検証実績は [VERIFICATION.md](VERIFICATION.md) に分離する。

## 基準量と符号規約

- 空力係数は全機の基準面積S、平均空力翼弦等の基準長c、基準翼幅bで無次元化する。入力と出力の基準量・座標系・モーメント基準点を揃える。
- VSPAEROの座標・係数を航空機体軸（x前、y右、z下）へ変換して飛行力学モデルに使用する。機体軸回転モーメントは順にCl、Cm、Cn、スケールはqSb、qSc、qSb。角速度はrad/s、姿勢角と線形微係数の評価はradを基本とする。ソルバー入力迎角・舵角はdeg。p̂=pb/(2V)、q̂=qc/(2V)、r̂=rb/(2V)。
- SIで飛行力学を扱う場合は、質量kg、密度kg/m³、長さm、慣性kg·m²を使用する。OpenVSPモデルの寸法を自動的にSIと仮定してよいわけではない。各機能の単位契約を確認する。

## ISA

対象はジオポテンシャル高度 -5000〜20000 m。下限-5000 mは海面下での利用を考慮した工学的な適用範囲の設定であり、全地球大気の保証ではない。11 kmで対流圏式から求めた圧力を等温層の基準とし、丸めた固定圧力比を使わない。温度偏差dTは標準気圧高度での温度偏差とし、気圧の再積分は行わない。絶対温度・密度・粘性係数は有限かつ正。Machと速度は非負、代表長は正。既存の速度配列の入力を維持する。Sutherland定数は変更せず、動粘性係数ではなく粘性係数と表記する。

標準温度T=T0−LH（H≤11000 m）、その上はT11一定。対流圏の圧力 `p=P0*(T/T0)**(g/(R*L))` は標準温度で計算し、等温層は `p=p11*exp(-g*(H-11000)/(R*T11))`。密度p/(R*T_actual)、音速sqrt(γRT_actual)。実装定数は `ISAspecification.py` に定義する。粘性式は同ファイルのSutherlandに基づく近似を使用する。

## ParasiteDrag

OpenVSP 3.50.5 `src/geom_core/AnalysisMgr.cpp` の `ParasiteDragFullAnalysis::SetDefaults()` にある `Re_L` は入力であり、`ParasiteDragMgr.cpp` の結果生成には存在しない。同ファイルの `ReynoldsNumCalc()` はUS Standard Atmosphere 1976モードで代表長を大気側の長さ単位へ換算してReynolds数を求める。結果 `Comp_Lref` はモデル長さ単位、`Comp_Re` は無次元、`Lref_Label` は代表長の単位を示す。

- `Re_L = Comp_Re / Comp_Lref_m`。全有効成分で相対許容誤差1e-6以内の一致を要求する。両方が-1の非適用行（公式ソースの欠損値）だけを除外する。無効な長さ、Re、非有限値、単位不明、配列サイズ不一致、全行非適用は拒否する。
- mm、cm、m、in、ft、ydをmに換算する。単位なしLUはSI換算の物理的根拠がないため拒否する。
- DataFrameの既存7列を維持する。`attrs['Re_L_unit']` は `1/m`、`attrs['Sref_unit']` はモデル長さ単位の二乗。`Sref` は独自にSI変換しない。指定した基準面積と返却値の数値一致を検査する。
- VSPAEROとParasiteDragのモデル形状・長さ単位・選択Geomの物理的一致は利用者の責任。単なる基準面積の数値一致は物理的同一性を保証しない。ゼロ速度での有害抗力計算は対象外。
- 既存の `CL=CLi, CD=CD0+CDi` の補正モデルを変更しない。大気モデル同士の詳細な高度・粘性規約の差やRe整合は別途確認する。

## 安定微係数と操縦舵面

公式 `src/vsp_aero/Solver/vspaero.C` の3277行付近と3395行付近にある定常有限差分安定微係数のCase表とTotal微係数表に対応する。一般的な複数Base Case、別形式のadjoint等のパーサーには拡張しない。

- 必須基準量、飛行条件、12係数のBase Aeroと12行のTotal微係数、7基本微係数列、存在する `ConGrp_N` 列を検証する。基準面積・長さは正、全数値は有限。Base表と微係数表の基準値も照合する。飛行力学利用時は正のVinf・密度を要求する。
- UTF-8（BOM可）で読み込み、文字化けした入力を黙って破棄しない。
- 明示 `control_map` を優先し、未指定の舵面だけを一意な名称で解決する。存在しない列・未知キー・同一列の重複割当・複数の自動候補は拒否する。固定番号へのフォールバックはない。
- 未割当の舵面へのゼロ入力は許容する。非ゼロ入力・未割当舵面を未知変数とするトリムを拒否する。これに伴い旧Notebook等で列番号を暗黙に仮定していた場合は明示設定が必要になる。

## 定常直線滑空

無推力、定常、横力なしを仮定する。質量を m、降下角を正の gamma とする。

```
L = m*g*cos(gamma)
D = m*g*sin(gamma)
gamma = atan2(CD, CL)
V = sqrt(2*m*g / (rho*Sref*hypot(CL, CD)))
```

`vsp_trimmed_sweep()` はネイティブ表面積分の合計 `CLtot/CDtot`（旧名CL/CDも可）を使用する。公式 `VSPAEROMgr.cpp` のPolar結果にこれらの合計列が存在することを確認した。`make_CDo_correction()` は補正後の `CL/CDtot_corr` を使用する。共通の小規模な速度計算関数で正値・有限性を検証する。CD=0は許容、CL<=0、CD<0は拒否する。`Weight` は後方互換のため引数名を維持するが、質量kgである。

## 滑空トリムの速度反復

`AnalysisVSPAERO.vsp_trimmed_sweep()` は元の速度推定用単点解析・昇降舵の一次元トリム・迎角ごとの継続法を利用する。`_trim_glide_at_fixed_alpha()` が速度について外側反復を行う。各反復で ISA に基づく Mach = V/a、Re = rho V cref/mu を更新し、実際に解析した CLtot/CDtot（旧名CL/CDも可）から V_eq = sqrt(2mg/(rho S hypot(CL,CD))) を計算する。受理条件は既存の CMy 許容値、abs((V_eq-V)/V) <= 1e-4、および abs(qS hypot(CL,CD)/(mg)-1) <= 1e-4。速度の更新は緩和なし、最大10反復。`max_trim_evaluations` は全外側反復における総トリム評価数であり、初期速度推定の1回を含まない。上限到達は例外、既存の finally で元の舵角を復元する。API引数は変更しない。

出力 `Velocity` は再評価されていない V_eq ではなく、最終係数を実際に解析した Mach/Re に対応する速度である。`gamma = atan2(CD, CL)`、`Vx`（km/h）、`vz`（m/s）を計算する。診断列は `SpeedIterations`、`SpeedRelativeResidual`、`ForceRelativeResidual`。`TrimFunctionEvaluations` と `TrimDuration_s` は外側反復すべての合計。既存のモデルの面積・長さがSI単位であること、空力係数が共通の基準量に基づくことが前提。Mach/Reの条件整合と、VSPAEROのWake収束・物理的な空力精度とは区別する。推力なし・横力を無視した定常直線滑空のモデルである。

## 定常旋回

`solve_steady_level_turn()`、`solve_steady_gliding_turn()`、`solve_rudder_limit_turn()` のキーワード専用引数 `inertia_tensor=None` を使用する。Noneは従来の準静的モデル（M=0）。指定時は重心回り、航空機体軸（x前、y右、z下）の3×3物理的な慣性テンソルを使用し、M = omega × (I omega) の残差を動圧・基準面積・軸別基準長で無次元化する。推力作用線は従来どおり重心を通る。既存の並進運動方程式・姿勢運動学は変更しない。

```python
import numpy as np
from openvsppy.aerodynamics.TrimTurnSolver import solve_steady_gliding_turn

# 数値は書式説明用。実機に対応する値ではない。
I = np.array([[1000., 0., -200.], [0., 1000., 0.], [-200., 0., 1500.]])
result = solve_steady_gliding_turn(
    {"V": 10., "Omega": 0.03, "beta": 0.}, "aircraft.stab", 100.,
    inertia_tensor=I,
)
print(result["moment_balance_model"], result["passed"])
```

`moment_balance_model` は `rigid_body` / `quasi_static`、`inertia_tensor` は使用した値またはNone。端点旋回にも同じ設定を伝達する。Vv–Gammaの `calculate_turn_trim_indices_from_stab()` と `calculate_rudder_limit_turn_indices_from_stab()` にも同引数があり、`postprocess_vv_gamma_cases(turn_inertia_tensor=I)` で明示的に選択可能。既存の6DOF用 `inertia` は旋回モデルを暗黙には変更しない。

固定速度は正の有限値、質量・密度・重力・残差閾値も正の有限値を要求する。未知速度には参照速度×浮動小数点epsilonの正の数値下限を設け、ユーザーの上下限と合わせる。初期推定が範囲外・非有限の場合は拒否する。固定値にも明示した境界条件を適用する。全残差と未知変数の有限性、境界と残差許容値、最適化成功を `passed` の条件とする。舵角・迎角等の機体固有の適用範囲は利用者が指定する。残差の成立は実機の飛行可能性や安全性を保証しない。

## 慣性テンソル

`aerodynamics/_inertia.py` に物理検証を共通化。全テンソルは有限・3×3・対称・正定値、主慣性モーメントの三角不等式を要求する（三角不等式の数値許容は最大主慣性モーメントの1e-12、平面質量分布の等号を許容）。6DOFでは既存の Ixz 符号規約（非対角要素=-Ixz）を保持する。線形・簡略横運動で利用する2×2ブロックについては正の対角・正の有限行列式を検証する。Iyyが入力されないため、三角不等式はそこで判定しない。成分展開した6DOF運動方程式自体は維持する。

## ガスト時間積分と完了判定

1-cosineの空間分布、符号、基準速度Vrefによる時間変換、機体軸固定ガスト近似は維持する。積分区間をガスト開始・ピーク・終了で分ける（ピークも履歴に残すため最大4区間）。作用区間のみ `min(user_max_step, Tg/40)`、前後は従来の適応刻み（または指定刻み）。Tg=2H/Vref。状態を次区間に引き継ぎ、境界重複行を除く。時間幅を浮動小数点で表現できない入力は拒否。正の有限H、Vref、t_final、有限Uds、非負の開始時刻を要求する。Udsは符号付きでゼロも可。

`calculate_crosswind_gust_response_indices()` の `crosswind_gust_success` は利用可能な履歴の評価成功、`crosswind_gust_completed` はガスト全区間を含むことを示す。終了時刻が範囲外なら終了時刻のロール応答と対応する指標はNaN。浮動小数点境界誤差に限り4 ULPまで許容する。時刻情報が欠落したCSVから完了を推測しない。開始・終了等の履歴attrsはCSVには自動保存されないため、後から評価する場合には設定値を明示的に復元すること。

## 簡略横方向モデル

`simulate_reduced_lateral_response_from_stab()` は Ixz を入力として受理し妥当性を検証するが、実際の簡略モデルではゼロとして扱う。`Ixz_effective=0` をattrsに記録。簡略化された慣性係数の分母は Ixx*Izz であり、実際のロール・ヨー加速度はそれぞれ L/Ixx、N/Izz。`calculate_linear_lateral_response_indices_from_stab()` の `simple_*` 指標も同じ分母から計算し、K2/K3と簡略時間履歴の整合を保つ。完全線形A/B行列と `linear_*`、`initial_*` 指標は従来の慣性連成を維持する。Ixzが非ゼロの既存簡略結果は数値が変わるため再計算が必要。

## 6DOFの初期トリム

完全な初期6分力トリムは求めない。`history.attrs` の `initial_body_force_residual`、`initial_body_moment_residual` は t=0 の実際の入力に対する運動方程式残差（単位系は入力と一致、SIならNとN m）。これは初期状態が完全トリムであることを示す値ではない。増分評価では同一の初期状態・同一のトリム舵角・推力・制御則を指定した無外乱の計算を別途実行し、共通時間で補間・差分を求める。特に方向舵ステップでは自動トリムを再実行すると初期条件まで変わるため、比較用の入力を固定する必要がある。従来の生履歴は保持する。

## 摩擦抗力補正

`make_CDo_correction()` は上下面の遷移位置 `xTr`（x/c、2値、各0～1）から平板経験式を用いる。Reは表の `Re_1e6` の100万倍。

```
Cf_turb(Re) = 0.455 / log10(Re)**2.58
Cf_lam(Re)  = 1.32824 / sqrt(Re)
Re_x = max(Re * xTr, 1000)
Cf_side = Cf_turb(Re) - xTr * Cf_turb(Re_x) + xTr * Cf_lam(Re_x)
CDo_corr = sum(Cf_side) * (1 + 2*t + 60*t**4) * interference_factor + CDpCL*CL**2
CDtot_corr = CDi + CDo_corr
```

tは翼厚比（0以上1未満）、干渉係数は正、CDpCLは非負。入力質量は正、Re>1、CL>0、CDi有限。補正有害抗力・最終CDは非負。全計算と検証成功後に入力DataFrameへ反映する。CD=0のL/D=Infは数学的極限として許容する。`Re>1` は計算可能条件であり、平板経験式の厳密な適用範囲は未調査。圧力勾配、剥離、遷移予測等を独自に解くものではない。`Vx` はkm/h、`vz` は正の沈下速度m/s。

## CST翼型

`CST.py` は固定クラス指数N1=0.5、N2=1で、正規化座標x∈[0,1]について

```
y(x) = x**N1 * (1-x)**N2 * sum(A_j * binomial(n,j) * x**j * (1-x)**(n-j)) + x * y_TE
```

を上下別に評価する。`dz` は半後縁厚（上面+dz、下面−dz）。既定係数は上面+0.17、下面−0.17の有限厚対称形状。入力CSVは上面後縁→前縁→下面後縁、翼弦線がX軸に一致し後縁中心と前縁Yが一致するもの。X/Yは同じ元翼弦長で正規化する。回転補正はしない。

クラス関数・後縁厚固定のため係数に対する線形最小二乗として `numpy.linalg.lstsq` を使用。上面A0=−下面A0を未知数の消去で満たす。ランク不足・非有限解は拒否し、失敗時の既存形状を保持する。各翼型の節点・前縁を独立管理し、上下面交差は有限サンプル点で検査する（全区間の数学的保証ではない）。

`get_section_area()` は厚さのBeta関数による解析積分 A/c²、`get_TE_angle()` は上下接線の符号付き挟角（deg）、`get_ler()` は厚さ等価前縁半径/c。上下前縁係数が対称なら r_LE/c=A0²/2。`get_thickness()` の最大値は生成節点上での値であり、連続最適化解ではない。

## Vv–Gamma形状計算

垂直尾翼容積比 Vv=Sv*lv/(Sw*bw)。幾何学的な台形翼セクションの面積加重代表1/4翼弦は、翼根・翼端の1/4翼弦位置xr、xtと翼弦cr、ctを用いて `xr + (xt-xr)*(cr+2*ct)/(3*(cr+ct))`。セクションMACは `2*(cr²+cr*ct+ct²)/(3*(cr+ct))`。全翼では面積加重で集計する。空力中心の厳密な推定ではない。

`RelativeDihedralFlag` に応じて相対角を絶対角へ累積し、追加傾斜を絶対角へ適用した後、元設定の角度へ戻す。展開スパンと投影Y/Zは別に管理する。弾性変形は楕円荷重・一定EIの片持ち梁モデルであり、EIや荷重の共通倍率を翼端変位による正規化で除く。小変形・所定荷重形状の近似。`elastic_wing_deflection_distribution()` が無次元形状と傾斜を評価する。有効上反角は片側の展開スパン座標y上で `∫ y*c(y)*Gamma(y) dy / ∫ y*c(y) dy`、セクション内の線形翼弦分布を解析積分する。

## 地面効果とメッシュ

地面効果は公式の座標変換を使用する。`VSP_Geom.C` 4255–4282のY軸回転と高さ移動に対応し、`z'=(x-xcg)sin(-alpha)+(z-zcg)cos(-alpha)+H` を解析メッシュ節点に適用。地面貫通を許容値1e-10*Brefで検査する。`InputAlpha_deg` を保持し、公式出力AoAとの差を区別する。舵面の追加変形は未検証。

メッシュ調整ではW・各Uセクション・対象キャップの辺長中央値を目標寸法と比較する。調整実施と目標寸法達成は別の状態であり、空力係数のメッシュ収束を保証しない。

## コンポーネント別ステディ安定微係数

VSPAERO 7.2.2 `WriteOutAerothermalDatabaseGeometry/Solution()` の第1計算メッシュレベルの渦辺力は倍精度、座標は単精度で保存される。`IntegrateForcesAndMoments()` に従いKutta edgeを除き、全機基準で `CF_i = sum(F_edge)/(0.5*Sref*Vref**2)`、`CM_i = sum((r_edge-CG) × F_edge)/(0.5*Sref*Vref**2*lref)`。作用点は辺端点の中点。lrefはx/z方向Bref、y方向Cref。SurfaceIDは符号を除いてVKEYの有効Part順から内部Component IDを検証し、元Geomへ集約する。SurfaceID 0の未割当辺は荷重ゼロのみ許容する。

LODのストリップ係数は局所幅ds・コードcで全機基準へ変換する。粘性力に `ds*c/Sref`、CG基準粘性モーメントに `ds*c*c/(Sref*lref)` を乗じる。Kutta node列とKutta edge接続を用いてストリップを割り当て、座標も照合する。LODの5桁小数の丸め半幅5e-6を各因子へ適用した積の上限を各ケースで加算し、有限差分で両ケースの上限を分母で除して伝播する。ADBのケースごとのHistoryとの差も微分時の許容に反映する。別途、非粘性荷重およびHistoryとstabの合計モーメント微係数を検査する。

各ケースで風軸変換後、公式Case表に記録された摂動量で前進差分を取る。Alpha/Beta/操舵はrad、p/rは `delta*b/(2*Vinf)`、qは `delta*c/(2*Vinf)`、Machはdelta、Uは `Mach_base*dC/dMach`。モーメントの符号は `CMl=-CMx, CMm=CMy, CMn=-CMz`。力の定義は表面積分で、公式stabの粘性込みTrefftz力と混同しない。幾何の違いによる空力干渉を含む全機解の荷重分解であり、コンポーネント除去差ではない。


## CompGeom

OpenVSP 3.50.5の `ComputeCompGeom` は全表面を三角形化し、交差・分割・内外判定によって結合表面を生成する。閉じた外向き表面の符号付き体積は `V = Σ p0·(p1×p2)/6`（各三角形の頂点）で求める。`Total_Wet_Vol` はトリミング後の表面積分、`Total_Theo_Vol` はトリミング前の総和。面積・体積はモデル長さ単位の2乗・3乗であり、SI単位への変換はしない。

| Results | 意味 |
|---|---|
| `Comp_Name` | TMeshの名前。対称コピーや同名Geomがあるので一意ではない |
| `Theo_Area`, `Theo_Vol` | トリミング前の面積・体積 |
| `Wet_Area` | トリミング後の面積寄与 |
| `Wet_Vol` | 近似体積寄与（独立した差集合の計算ではない） |
| `Total_Theo_Area`, `Total_Theo_Vol` | トリミング前の総和 |
| `Total_Wet_Area`, `Total_Wet_Vol` | トリミング後の全体面積・体積 |

`Wet_Vol` は公式 `PostIntersectTrim()` における `Theo_Vol * Wet_Area / Theo_Area` を初期推定値とした全体体積の配分処理であり、Geom別の重複除去後体積と解釈してはいけない。Geom ID別の単体体積は、各IDを単独で解析して得る。

閉じた正体積形状のグループA・Bでは `a=V(A)`、`b=V(B)`、`u=V(A∪B)` をそれぞれ `Total_Wet_Vol` から取得する。積集合は `a+b-u`、AからBを除いた差集合は `u-b`、逆差集合は `u-a`、排他的論理和は `2*u-a-b`。各グループに複数Geomを指定可能。これらはスカラー体積の計算であり、ブーリアン形状そのものは返さない。微小干渉では差分誤差の影響が大きく、負の微小値を黙ってゼロに丸めない。Negative Volumeを含む解析では `Total_Wet_Vol` は切削を含むトリミング体積となり、上記の通常の和集合解釈を無条件には適用しない。

精度はテッセレーション、閉合・法線、微小交差、接触・一致表面に依存する。`Num_Degen_Tris_Removed`、`Num_Open_Meshes_Removed`、`Num_Open_Meshes_Merged` と対応する名前を返す。公式 `MeshGeom::IntersectTrim()` は `deleteopen=false` であり、閉合しないメッシュが残り得る。診断値がゼロでも閉合性の保証ではない。用途に応じて形状の閉合確認、Tessellation収束性評価、独立した解析解との比較を行うこと。

実装根拠（OpenVSP 3.50.5公式C++ソース）：`geom_api/VSP_Geom_API.cpp` の `ComputeCompGeom()`、`geom_core/Vehicle.cpp` の `CompGeomAndFlatten()`、`geom_core/MeshGeom.cpp` の `IntersectTrim()`、`geom_core/TMeshUtil.cpp` の `PostIntersectTrim()` と `MergeRemoveOpenMeshes()`。

## Visibility

OpenVSP 3.50.5 の `GeometryAnalysis` に含まれる `VISIBLE_FROM_POINT_ANALYSIS` と `VISIBLE_AT_SURF_ANALYSIS` を利用する。どちらも CSG 処理後の三角形メッシュに基づく幾何学的な直線視認性であり、反射・回折・散乱、流体、音響などの物理解析ではない。

- From Point (Continuous): 球面投影と Clipper2 のポリゴン演算。`Vis_Boundary` の各リングを別個に取得し、Azimuthの符号反転・頂点順反転を行う。穴や±180°の継ぎ目を保持する。八分空間の可視率 f_i から可視立体角を `π/2 * sum(f_i)` として計算する。ラベル U/D, A/F, R/L はネイティブ定義を保持。
- Look At（Experimental）: CSG、掃引メッシュ、遮蔽除去、面積積分。単一方向の結果であり、全面積や面積率を直接意味しない。Surface/Tag/SubSurface の集計は互いに重複する。ID欠損と面積0は区別する。座標系は observer d=(-cos(el)cos(az), cos(el)sin(az), sin(el))、角度は度で受け付ける。座標系は静的ソースから導出し、From Pointの非対称モデルで6方向の判定を実機確認した。Look Atの一般的な数値精度は未確立。

直線の等半径円筒流路（半径 R、長さ L）では点の半頂角は atan(R/L)、立体角は 2π(1−cos(α))。面の可視面積は s=L tan(α) に対する円の重複面積 `2R² acos(s/(2R)) − (s/2) sqrt(4R²−s²)`（0≤s≤2R、s≥2Rでは0）。可視投影面積は可視実面積×cos(α)。評価点を入口側に ε だけ動かした場合、点の理論式の L は L−ε に置換する。平行観測、直線・等半径・平面端面の仮定。

ファン面識別: `TO_FACE_NEG` / `TO_FACE_NEG_ONLY` は閉じた負体積を生成するが、ファン面と流路壁は同じ主サーフェスを構成する。`INLET_OUTLET + FLOWTHROUGH` の `RollU(infaceu)` 後はファン側が Umin、lip 側が Umax となる。よって `CapUMax` の微小オフセットを一律にファン面の変位と見なさない。`SS_LINE` の U はマッピングされた値であり、トリム後の U01 と同一とは限らない。候補モデルは元の `InletFaceU` と LT を使用する。v20261128.3のWetted Area and Volumeでタグ面積とその残存を確認したが、Look Atの面積異常は未解決。通常の円筒のフラットCapとは分離して評価する。

主な根拠: `GeometryAnalysisMgr.cpp` (GetSecondaryPt/Evaluate)、`ProjectionMgr.cpp` (PointOcclusionPath/VisibilityPost/OctantDomainPath)、`TMeshUtil.cpp` (LookAtVisibility)、`TMeshSweptVolume.cpp`、`GeomEngine.cpp` (UpdateEngine/roll_t/UpdateFlags)、`VspSurf.cpp` (TrimU/InitUMapping/CapU)、`Vsp1DCurve.cpp` (Roll/Trim/CapMin/CapMax/Invert)、`SubSurface.cpp` (SSLine/SSLineSeg)。

精度は Tessellation、CSG、球面投影、端面の位置と法線、面タグに依存する。ネイティブ `GeometryAnalysisCase` デストラクタにメッシュ解放処理が明示されていないため、連続角度掃引前にメモリ使用量を測定する。PythonからのCase削除だけでネイティブメモリの完全解放を保証しない。

### v20261128.3 原因究明の根拠

- `GeomEngine.cpp` の `RollU(infaceu)` 後、今回の7断面モデルのInlet Face/Lipは内部U=0/1となる。`TrimU` でこの区間を残し、`CapUMin` がファン側、`CapUMax` がリップ側。`Vsp1DCurve::CapMin/Max` は元U=-1の区間を追加する。`SSLineSeg::Update` は `InvertUMapping` を通るため、5/6を指定した現行タグを生成後の正規化U=5/6と解釈してはいけない。Code-Eli `bezier.hpp::numzerocrossings()` は端点ゼロも符号変化として検出する実装だが、`Vsp1DCurve::Invert()` は最初の解を採用し、解がない場合には入力値を返す。従って5/6・LTは静的には妥当な候補であり、実際のタグ範囲を確認する前に変更しない。
- `GeometryAnalysisMgr.cpp::Evaluate` の `COMP_GEOM` は `IntersectTrim` / `PostIntersectTrim` を実行し、`WetArea_Volume` に `SubSurf_Theo_Area` と `SubSurf_Wet_Area` を返す。Look At側は `CSGMesh(..., true)` を使用し、完全に同一の処理ではない。比較は原因候補を絞るためで、面積一致のみではCSG後の局所形状・法線・閉合性を保証しない。
- 直線流路の基準体積13π、全濡れ面積30πは、理想円筒・平面端面・R=1の切削が成立する場合の値。
- `ProjectionMgr.cpp::MeshToSphericalPathsVec` の三次元線形補間による細分化は、投影後の角度間隔を1°以下に保証するものではない。極処理・Clipper2補集合により微小な偽可視領域が存在する可能性があるが、今回の原因とは未確定。最大仰角のみでなく全境界・立体角・方向プローブを確認する。
- Look Atは `TMeshSweptVolume.cpp` の10段階掃引、自己交差・分割、通常の `igl::winding_number` が負荷の候補。どこで600秒を消費したかは旧ログが空のため特定できない。

### v20261128.4 掃引条件の調査

`PGMesh.cpp::PGEdge::SilouetteEdge` は隣接面の内積の三値符号（負・ゼロ・正）を比較するが、`PGMesh::IdentifyShadow` は内積が正の面だけを移動対象とする。負とゼロの組ではシルエット判定が真で移動対象が両方偽となる。`TMeshSweptVolume.cpp::CreateTMeshPGMeshSweptVolumeTranslate` は面移動後に抽出済みループを掃引し、余分な側面や非多様体接続が生じ得る。実際に今回の三角形の内積がゼロであるか、Winding Numberが誤分類したかは未確認。`PGMesh::ExtrudeEdgeLoop` は側面に隣接面タグを引き継ぐ。`TMeshUtil.cpp::LookAtVisibility` はモデル対角線長×1.1の変位を`SetIgnoreShadow`へ渡すため固定許容値1e-6はスケールに依存する。

From Pointの今回の実測では極付近に4つの偽可視領域が存在し、最大仰角88.55°の原因になった。主要領域の境界・立体角は理論と整合する。当時は球面投影のどの処理が偽可視領域を生んだか未確定だった。自動除去は実際の小領域を失うため行わない。

Look Atは標準機能を実験的機能として維持する。正面0°と微小斜角1°の比較は上記不整合と関連する仮説の観察で、解決策として角度を変更するものではない。本体改修および独立した視認性計算は採用しない。

### v20261128.5 機能の位置付け

Windowsのv20261128.4実測では同一の低密度StraightDuctに対して正面0°でFanFaceのWet/Proj面積がともに0、1°では3.0170589661/3.0165994534となった。0°では全投影面積も環状前面相当の9.364952896に減少する。方向指定前のCSG処理が共通であり、未加工のネイティブResultsに異常があることから、方向依存の掃引・判定が有力な原因。上記シルエットの不整合との関係を支持するが、内部メッシュや個々のWinding Numberを観測していないため因果を確定しない。

Look Atの公開関数は常にstderrにWARNINGを出す。結果補正、角度変更、任意の微小領域削除は行わない。From Pointも極付近の偽可視領域を含む全リングを返す。正式機能としての位置付けは、任意の形状・方向に対する精度保証を意味しない。

### v20261128.6 最終整理

From Pointの非対称モデルで外周・穴の向きと6方向の判定が期待値と一致した。これは限定条件の検証であり、全球面の境界精度や完全遮蔽を保証しない。公開関数とVSP3はv20261128.5と同一。詳細は [VERIFICATION.md](VERIFICATION.md) を参照。

### 境界種別と判定上の制約

`ProjectionMgr.cpp` の `Point_Visibility` Results における `Poly_Visible` は返却境界の種別（可視=true、遮蔽=false）であり、領域の存在判定ではない。ラッパーは `PolyVisibleFlag=1` を指定する。直線流路の実測で極付近の偽可視領域が確認されているため、`Num_Polygons` や `Visible_Solid_Angle` のゼロ／非ゼロだけで完全遮蔽を保証しない。全リングを保持し、閾値処理や経験的補正は行わない。

## 汎用軸対称ナセルの設計（v20261128.9 / .10）

背景: Christie, Heidebrecht & MacManus (2017), *An Automated Approach to Nacelle Parameterization Using Intuitive Class Shape Transformation Curves*; Tejero et al. (2019), *Multi-objective optimisation of short nacelles for high bypass ratio engines*; *Short engine intakes: Design and trade-off aerodynamic recommendations* (2023)。設計変数の選定の参考であり、以下の数値は本サンプルの提案値。論文の最適形状、実機データ、CFD検証値ではない。

ファン半径1、ハイライト半径0.95、面積縮流比1.2、スロート半径 Rt=0.95/sqrt(1.2)=0.8672273827。スロートX=0.26、ファンX=1.30。リップ内面の参照半径 r=0.95-(0.95-Rt)*sqrt(1-(1-x/0.26)^2)。ディフューザは t=(x-0.26)/1.04、r=Rt+(1-Rt)*(3t^2-2t^3)。平均拡大半角約7.28°。最大半径1.25 at X=1.10、全長3.60、後端半径0.82、Outlet Face X=3.15・半径0.72。軸対称、中心線X軸、非回転断面、寸法単位m想定。排気口は浅い凹部であって貫通流路ではない。

元の24断面の順序は Inlet Lip → 外形 → Outlet Lip → Outlet Face → Fan Face → 内部流路 → Inlet Lip（重複終端）。`STACK_LOOP` と `ENGINE_GEOM_INLET_OUTLET` / `ENGINE_GEOM_FLOWTHROUGH`、入口・出口とも `ENGINE_MODE_TO_FACE`。3.50.5 `GeomEngine.cpp::UpdateEngine` はInlet Faceの元UでRollUし、両FaceをTrimU・POINT_END_CAPで閉じる。`StackGeom.cpp::UpdateSurf/EnforceOrder`、`XSec.cpp::StackXSec::GetScale` とプリセットの接線方向（入口+90°、戻り流路−180°）を参照。Skinningは断面の接線を非ゼロ、内部断面Continuity=1とし、リップを半径方向、スロート・最大径・Faceを軸方向の接線で拘束する。その他の接線は隣接単位弦の二等分方向。接線Strengthは0.7（リップ0.6）。G2連続性は保証しない。v20261128.9の実測サンプリングで形状ゲートを満たし、.10ではFineモデルを再生成せず採用する。

### 参照式（検証専用）

軸上の評価点 xp=1.299 から前方に見える円錐の半角は theta=min atan2(r(x),xp-x) (0<=x<xp)、立体角は 2*pi*(1-cos(theta))。提案参照曲線では制限位置 x≈0.02233、theta≈35.67214 deg、Omega≈1.178932 sr。実生成形状では実測半径分布から別途評価する。公開APIは標準OpenVSP結果をそのまま返し、参照式による補正は行わない。前方4八分空間の合計は診断専用で、全リングを保存する。既知の偽可視領域および完全遮蔽判定の制約は従来どおり。

回転体の閉じた子午線について、サンプリングした半径から V=pi*∫r² dx（ループの向きに従う符号付き積分）、S=2*pi*∫r ds を面積・体積の参照値とする。断面位置、円形性、平面性、内外面の分離、単調性、接線連続性の確認はサンプリング検査であり、連続CADの自己交差不存在の数学的証明ではない。

### 正式収録モデルの実測と面識別（v20261128.10）

採用モデルは `Visibility_Nacelle.vsp3`（Fine、Tess_W=129、Tess_U=17、SectTess_U=17）。ファン面のSS_LINEは元U=15/23、LT（Umin側キャップの識別）。保存・再読込後のTheo/Wetタグ面積3.140566581799583 m²で確認した。生成後の正規化Uとは異なる。入口側と出口側をTO_FACEで閉じ、Negative Volumeは使用しない。

実生成形状のサンプリング参照値は半角35.735170599°、立体角1.182965636951 sr。前方4八分空間の実測合計1.182618472374 sr（−0.02934697%）、全方向の値1.182697194355 sr。実測半径分布と理想設計曲線は異なる。前方合計は検証に限って使い、公開関数の全リングと全方向の値を変更しない。Negative Volumeを用いない場合にも極付近の偽可視4領域が再現された。今回の全領域のC++内部トレースは未実施。

## コンポーネント荷重の付加出力と地面効果（v20261130.0）

`VSP_Solver.C` の定常 `CalculateForces()` / `OutputForcesAndMomentsForGroup()` と、後続の `CalculateVelocitySurvey()`、`CalculateQuadTreeVelocitySurvey()`、`WriteFEM2DGeometry/Solution()`、`WriteOutTecPlotFile()` は別処理。追加出力の有無だけで荷重の定義を変更しない。`vspaero.C` の `DoGroundEffectsAnalysis_` は機体をCG回りに回転し、CGのZを指定高へ移動、内部AoAを0とする。原点基準の非粘性モーメントからCG基準への移送は、実効CGとネイティブの力を用いて `CM_G = CM_O - diag(Bref,Cref,Bref)^(-1) (r_G × CF_i)`。指定AoAで風軸変換を再実施しない。ADBのfloat32座標から再計算した面積と保存されたキャッシュ面積の差は構造破損とは独立した診断値であり、元データは保持する。


## 定常Group後流力の反復混入補正（v20261130.2）

公式3.50.5の `VSP_Solver.C::IntegrateForcesAndMoments()`（29368付近）では全機の `CFwx_/CFwy_/CFwz_` はゼロクリア（29528）されるが、Groupの `CFiwx()/CFiwy()/CFiwz()` は同じ初期化ループ（29387付近）にない。29640–29667で同じTrefftz力を加算し、30139–30141で `K=0.5*Sref*Vref^2` により無次元化する。`ComponentGroup.C::ZeroForcesAndMoments()` は初回を初期化する。定常反復では生Group値 G_k = C_k + G_(k-1)/K。したがって C_k = G_k - G_(k-1)/K。直前値は補正済み係数でなく生出力を用いる。全機Polarを個別Groupに配分しない。Vref の規則は `vspaero.C` 1096–1097、1172–1198に従う。

後流風軸変換は公式30165–30167の式（CLiw=-X sin(alpha)+Z cos(alpha)、CDiw=(X cos(alpha)+Z sin(alpha)) cos(beta)-Y sin(beta)、CSiw=(X cos(alpha)+Z sin(alpha)) sin(beta)+Y cos(beta)）。後流合計は補正後非粘性成分に元の粘性成分を加える。地面効果ではネイティブ内部角を使用。39係数中12係数のみを補正する。

GroupとHistoryの小数12桁出力の半幅q=0.5e-12。H0（混入なし）の照合に2q、H1（混入あり）にさらにq/K（初回はゼロ）と浮動小数点演算の余裕を用いる。実装では64機械epsilonと比較量の絶対値の和を乗じて加算・除算誤差の保守的な余裕とする。復元の誤差評価は q*(1+1/K) と減算項に比例する浮動小数点余裕、風軸投影のL1上限、最終保存丸めを考慮する。これは公式ソルバー自体の数値誤差・物理精度の保証ではなく、有限精度テキストからの復元に対する保守的な数値ゲートである。元データの失われた有効桁を復元できない場合は拒否する。補正後の既存加算整合性検証を省略しない。

## 多点From Pointによる可視面積率（v20261201.2）

対象面 S、観測方向 d に対して可視指示関数 V(x,d) を面積積分する。可視実面積率 [%] = 100 ∫_S V(x,d)dS / A_S ≈ 100 Σ_i w_i V(x_i,d) / Σ_i w_i。投影面積率ではない。点は自由空間側に微小オフセットする。平面片面評価では d=(-cos(el)cos(az), cos(el)sin(az), sin(el)) と表側法線 n の内積が正の方向のみ評価する。`normal=None` は全方向の生結果を保持する。

円形面の等面積Sobol点は (u,v)∈[0,1)^2 から r=R√u, θ=2πv と変換する。同一scramble/seedで2のべき乗に拡張すれば点列の先頭を保持できる。均等重みでは面積率の離散幅は100/N pt。角度格子の分解能と面積率の積分精度は独立。収束差は真値との差を保証せず、独立スクランブル、ネイティブメッシュ・オフセット感度も必要。

Clipper2 NonZeroに合わせ、個別点ごとに全リングの向き付き交差数を加算して非ゼロを可視と判定。半開走査線規則で辺上を決定的に扱うが物理的な境界精度を意味しない。角度領域の切断済みリングを維持し、unwrapしない。0.5°格子はセル中心なので極と±180°そのものを避ける。穴・島・独立領域を保持し、微小領域は除去しない。

標準C++ `ProjectionMgr.cpp::PointVisibility()` は複数点の遮蔽領域をIntersectして一つの可視領域を返す。個別の寄与を保持しないため面積積分には直接使えない。今回のPython実装は独立した単一点From Pointのみを呼び出す。CSG再計算は省略しない。理想円筒解析解は上記Visibility節の重複円面積式を参照。面からのオフセットによるLの差と、テッセレーション・ポリゴン演算・積分誤差を区別する。


## CFD Mesh

OpenVSP 3.50.5の `src/cfd_mesh/CfdMeshMgr.cpp` (`GenerateMesh`, `RemoveInteriorTris`, `WriteTaggedSTL`)、`Surf.cpp` (`TargetLen`)、`Mesh.cpp`、`src/geom_core/GridDensity.cpp`、`src/geom_api/VSP_Geom_API.cpp` を実装の根拠とする。ネイティブの曲面交差、初期三角形分割、内部面除去、再格子化を利用し、Pythonで格子生成を再実装しない。

- `BaseLen` は最大目標格子長、`MinLen` は曲率による細分化の下限であり最終辺長の絶対下限ではない。`MaxGap` は曲率円の矢高に基づく格子長制御であり、最終STLの最大形状偏差を保証しない。`NCircSeg` は局所曲率円の分割数。`GrowRatio` は目標格子長の空間変化を制御する。
- Analysis Managerの `GrowthRatio` / `GrowRatio` の名称不一致を避け、専用APIを使用する。`Vehicle::UpdateManagers()` は `CfdMeshMgr::Update()` を呼ばないため、相対長は `GridDensity::Update()` の関係を明示的に適用する。選択Geomの `BBox` Parm（対称コピーを含む）から対角長Dを取得し、BaseLen=BaseLenFrac×D、MinLen=MinFrac×BaseLen、MaxGap=MaxGapFrac×BaseLenを相対モードの項目に適用する。明示長はABSへ変更する。モード・実効値をJSONに記録する。保存済みSourceは変更しない。
- 厚みを持つ `CFD_NORMAL` 面を対象とし、Half Mesh、Far Field、Wake、Mode、四角形化を無効にする。負体積・透明面等は初期対応外。動的な表示SetはユーザーSetに固定してから実行する。モデル単位のまま座標を出力し、SIへの自動変換はしない。
- STLの全regionを統合して、完全一致する頂点を共有頂点とみなし、辺の共有数・向き・重複面・退化面を調べる。閉じた辺多様体では頂点周りの面の連結も検査する。近接頂点の接合や座標丸めは行わない。頂点リンクの検査を行えない不正格子はその旨を記録する。
- 三角形面積は外積のノルムの1/2、形状品質は `Q=4*sqrt(3)*A/(a*a+b*b+c*c)`。符号付き体積は共通の基準点からの三角形ごとの符号付き四面体体積の和。開曲面・交差面では物理的な体積と解釈できない。閉曲面の向きが全体で反転していても共有辺の向きは整合し得るため、連結成分ごとの符号付き体積も記録する。
- 検証は基本的なトポロジーおよび幾何学統計に限定する。STLに書かれた法線と頂点順の一致、自己交差、入れ子形状、内部流路の保持、外向きの判定、元OMLとの距離は保証しない。各regionの閉曲面性を要求しない。OpenFOAM側でも `surfaceCheck -checkSelfIntersection` と格子品質・形状の検証を行う。

## CompGeomによるSTL出力

通常のSTLは `Geom::CreateTMeshVec()` の曲面分割を利用する。CompGeomは `Vehicle::CompGeomAndFlatten()` と `IntersectTrim()` により、離散三角形の交差、分割、内外判定を行う。生成したMeshGeomを通常の `ExportFile(..., EXPORT_STL)` で出力することで、部品間の内部表面を除いた離散表面を得る。CompGeomも局所分割にTriangleを使用するため、交差処理の異常終了や不正な格子が生じる可能性は残る。

### 曲面分割と三角形数

`GetUWTess01()` が返す各曲面のU、W方向の評価点数をそれぞれ $N_U, N_W$ とすると、初期三角形数は $2(N_U-1)(N_W-1)$ と概算できる。対称複製を含む全曲面について加算する。翼の前縁・後縁や端部の処理により、Parmの設定値と実際の評価点数は一致しない場合がある。CompGeomの `Total_Num_Tris` は共面パッチ処理後の初期数であり、最終出力数は交差分割と内部面除去に依存する。最終STLの枚数制限は成果物の上限であり、ネイティブ内部のピークメモリを制限する機能ではない。

### 単一solidと複数solidの出力

OpenVSP 3.50.5の `Vehicle.cpp`、`TMesh.cpp`、`TMeshIO.cpp`、`PntNodeMerge.cpp`、`PntNodeMerge.h`、`BndBox.cpp` と同梱 `nanoflann.hpp` の実装に基づく[1]。

単一solidの出力は `WriteSTLTris()` を用い、特定の辺の長さがモデル単位で $10^{-6}$ 以下の三角形を除外する。複数solidの出力は `BuildIndexedMesh()` を経由し、`IndexTriVec()` によって頂点番号を付与する。`IgnoreDegenTris()` は同じ頂点番号を二つ以上持つ三角形を除外する。残りの三角形の座標は `WriteStlByTag()` が元の座標のまま書き出す。

`IndexTriVec()` はBounding Boxの最大軸方向寸法を $L_{\max}$ として、`tol = max(Lmax * 1e-10, DBL_EPSILON)` を設定する。`IndexPntNodes()` はこの値を `radiusSearch()` に直接渡すが、同梱nanoflannの `L2_Simple_Adaptor` は二乗距離を返す。したがって実際の探索条件は

$$
\|\boldsymbol{x}_i-\boldsymbol{x}_j\|_2^2 < \max(10^{-10}L_{\max},\epsilon_{\mathrm{mach}})
$$

である。ここで $\epsilon_{\mathrm{mach}}$ は `DBL_EPSILON`、座標はモデル単位の数値である。CRM-HSの最大寸法64.3501 mを用いた場合、実効探索半径は約80.2 µmとなる。この処理では有限面積の微小三角形も除外され得るため、閉曲面性の維持を優先して単一solidの出力を標準とする。複数solidの出力における実際の欠落枚数は形状と処理順序に依存する。CRM-HSの複数solidによる全機出力の実測は未実施である。

### 数値的な境界頂点の座標統一

完全一致での頂点識別では、浮動小数点演算による微小な座標差を開放辺として検出する場合がある。CompGeom出力に限り、開放辺に接する頂点について、Bounding Box対角長の $10^{-12}$ 倍以内で座標を統一する。各グループの全頂点間距離が上限内であること、既存頂点を代表点とすること、三角形数・Region・向きが保持されることを要求する。面積・符号付き体積の変化は補正前の絶対値の $10^{-9}$ 倍以下とし、補正済みSTLを再読込して完全一致で基本検査する。処理対象は数値的な座標差に限定され、穴埋めや再分割は行わない。

### 離散曲面の品質

頂点数 $V$、辺数 $E$、三角形数 $F$ からEuler標数 $\chi=V-E+F$ を求める。単一の閉じた向き付け可能な多様体として基本検査に合格した場合、種数は $g=(2-\chi)/2$ として記録する。これらの指標は格子接続の特性を表し、自己交差や局所的な形状偏差を保証しない。CRM-HSにおける実測結果は[STL検証](../examples/models/CRM-HS/validation/stl/README.md)に示す。

## 参考文献

[1] OpenVSP, [OpenVSP 3.50.5 source code](https://github.com/OpenVSP/OpenVSP/tree/OpenVSP_3.50.5).
