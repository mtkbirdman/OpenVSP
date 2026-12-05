# OpenVSP / VSPAERO Python解析ツール

OpenVSP / VSPAEROをPythonから利用し、航空機の空力解析・飛行力学解析・形状生成・可視化を行うリポジトリです。解析コード、Notebook、サンプルモデル、テストを収録しています。

利用する機能に応じて、OpenVSP本体、互換性のあるPython API、VSPAERO実行ファイルを別途用意してください。

## 1. できること

| 分野 | 機能 |
|---|---|
| 空力解析 | 迎角・Mach・Reynolds数のSweep、安定微係数、コンポーネント別6分力、地面効果 |
| 飛行性能・飛行力学 | 寄生抗力補正、縦トリム、定常旋回、ラダー応答、横風突風、Vv–Gamma Chart |
| 形状・メッシュ | CST翼型、翼たわみ・上反角、メッシュ分割の調整、CompGeom（表面積・体積、STL出力）、CFD Mesh（STL表面格子）、視認性解析（点、面は実験的） |
| 可視化 | VSP3多方向撮影・動画、ADBの圧力分布画像 |

## 2. 環境構築

- Python 3.10以上。ただしネイティブOpenVSP APIを使う場合は、配布APIのビルド対象Pythonと共有ライブラリに適合する環境が必要です。
- ネイティブ対象版: OpenVSP 3.50.5 / VSPAERO 7.2.2。公式ソルバーを無改修で利用します。
- NumPy、pandas、SciPy、Matplotlib。撮影・動画関連にはPillow、imageio-ffmpeg、NotebookにはJupyterが必要です。

公式情報: [OpenVSP](https://openvsp.org/) / [Python API](https://openvsp.org/pyapi_docs/latest/)

Windows PowerShellで、リポジトリルートと既存のConda環境を指定します。環境名とパスは変更してください。

```powershell
Set-Location 'C:\path\to\OpenVSP'
conda activate vsppytools.3.50.5
python -m pip install numpy pandas scipy matplotlib pillow imageio-ffmpeg jupyter pytest
$env:PYTHONPATH = (Resolve-Path '.\src').Path
```

不足しているPythonライブラリを導入し、ネイティブ解析の前にOpenVSP APIの動作を確認します。

```powershell
python -c "import openvsp as vsp; print(vsp.GetVSPVersion())"
$env:VSPAERO_BINARY = 'C:\path\to\vspaero.exe'
```

上記のPYTHONPATH設定で`src/`を参照できます。Notebookは原則として先頭セルで`src/`をインポート可能にします。

## 3. 最初の解析

次の例は、G103Aの全機とGeom別の空力係数を計算します。OpenVSP Python APIとVSPAEROが必要です。保存先は未作成のディレクトリを指定します。

```python
from openvsppy.vspaero.VSPAEROComponentForces import vsp_component_sweep

polar, groups = vsp_component_sweep(
    "examples/models/G103A/G103A.vsp3",
    alpha=[0., 2., 4.], mach=[0.0857102], reynolds=[2.12e6],
    beta=[0.], ncpu=4, output_dir="results/G103A_component",
)
print(polar[["AoA", "CLtot", "CDtot", "CMytot"]])
print(groups[["AoA", "GroupID", "CLtot", "CMiy"]])
```

`.polar` は全機、`.group.polar` はGeom別係数です。元VSP3は変更しませんが、OpenVSP APIの現在のロード済みモデルは置き換わります。未収束の場合は警告と収束状態を保存します。CG基準の粘性・合計モーメントは一般に取得できません。出力の詳細は [コンポーネント解析仕様](docs/component_forces.md) を確認してください。

準備済みソルバー入力からは `run_component_sweep()`、保存したADBからは `capture_adb_cp_views()` を使用でき、OpenVSP Python APIは不要です。

### コンポーネント解析の付加出力と既知の制約

公式VSPAERO 7.2.2の定常Group後流力の反復初期化漏れに対し、確認済みバイナリとネイティブ反復履歴に基づく数理補正を適用します。表面荷重・粘性力・モーメント・生ファイルは変更せず、補正後も従来の荷重検証を行います。`groups.attrs['WakeForceCorrection']` で適用状況を確認できます。未確認バイナリの混入は自動補正しません。

**既知のソルバー制約：** OpenVSP 3.50.5 / VSPAERO 7.2.2には、前縁Edgeの探索に失敗すると未初期化の `LE_Edge_` を参照し得る欠陥があります。G103A由来Mixedメッシュでの粘性荷重の実行間非再現性は、保存データとソース調査によりこの欠陥との強い関連が示されました。間欠的なアクセス違反との因果関係は未確定です。公式ソルバーは無改修で利用し、粘性荷重の独自補正は行いません。正常終了・荷重総和の一致は粘性荷重の物理的妥当性を保証せず、観測された実行間差も真値に対する誤差上限ではありません。Windowsでの統合検証は154/156合格（後流補正8/8、G103A VSP3統合3/3、独立実行間比較2件不合格）でした。粘性荷重の再現性には残存する制約があります。詳細は [コンポーネント解析仕様](docs/component_forces.md#公式ソルバーの既知の制約) と [検証記録](docs/VERIFICATION.md) を参照してください。

準備済み `.vspaero` の `NumberOfQuadTrees`、`NumberofSurveyPoints`、`Write2DFEMFile`、`WriteTecplotFile` を利用できます。全条件の要求出力を保存し、代表ReのQuadTreeはADBと同じケース番号に再付番します。準備済み入力では `run_component_sweep(..., ground_height=2.5)` による一定CG地上高のCLI解析にも実験的に対応しました（検証範囲は下記文書参照）。VSP3経由のMode・GroundEffect、Mach ≥ 1、半裁対称解析、推進・非定常・コンポーネント別安定微係数は未対応です。詳細は [コンポーネント解析仕様](docs/component_forces.md) と [検証記録](docs/VERIFICATION.md) を参照してください。

### CompGeomによる表面積・体積

OpenVSP 3.50.5の標準CompGeomを実行します。VSPAEROソルバーは不要です。

```python
import openvsp as vsp
from openvsppy.geometry.AnalysisCompGeom import vsp_comp_geom
from openvsppy.core.util import find_one_geom

vsp.ClearVSPModel()
vsp.ReadVSPFile("examples/models/G103A/G103A.vsp3")
vsp.Update()
components, summary = vsp_comp_geom(vsp)
print(components)
print(summary["Total_Wet_Vol"])

wing = find_one_geom(vsp, "WingGeom")
_, wing_summary = vsp_comp_geom(vsp, geom_ids=[wing])
print(wing_summary["Total_Wet_Vol"])
```

`geom_set` または `geom_ids` を指定可能（同時指定不可）。両方省略時は全Geom。`components` はネイティブTMesh行のDataFrame、`summary` は全体面積・体積とメッシュ診断のdictです。`Total_Wet_Vol` は通常の閉じた正体積形状の和集合体積、`Wet_Vol` は近似的な配分値であり個別の厳密な差集合体積ではありません。単位変換は行いません。生成MeshGeom・今回のResultsを削除し、Set・表示・出力フラグを復元します（GUI選択状態は復元しません）。開いたメッシュ・負体積・離散化誤差などの制約は [THEORY.md](docs/THEORY.md#compgeom) を参照してください。積集合・差集合・XORの利用例は [CompGeom Notebook](examples/notebooks/comp_geom/example_comp_geom.ipynb) に収録しています。

### CompGeomによるSTL出力

外部の流体格子生成に用いる表面形状は、`vsp_export_stl()` で出力できます。既定ではCompGeomで部品間の交差を処理し、内部面を除いた三角形を一つの `solid` にまとめたASCII STLとして保存します。

```python
from openvsppy.geometry.AnalysisSTL import vsp_export_stl

regions, summary = vsp_export_stl(
    "examples/models/CRM-HS/CRM-HS.vsp3",
    "results/CRM-HS.stl",
    geom_set=6, trim=True, multi_solid=False,
)
print(summary["Basic_Validation_Passed"])
```

この例は保存済みの曲面分割設定を使用します。CRM-HSの形状精度を改善する推奨条件と具体的な指定方法は[モデルの説明](examples/models/CRM-HS/README.md#stl出力時の推奨分割設定)を参照してください。生成時に分割倍率または部品別の設定を指定でき、入力VSP3は変更しません。初期三角形数の推定上限は25万枚、最終出力上限は50万枚です。ネイティブ処理を子プロセスで実行し、既存出力を上書きせず、失敗時の診断資料を保持します。

交差処理済みSTLに数値的な境界頂点の座標差がある場合は、許容差内で座標を統一し、再読込したSTLを完全一致で検査します。補正時は元のSTLを `.raw.stl` として保持します。`trim=False` は交差処理前の部品表面です。`multi_solid=True` は微小三角形が除外される可能性があるため、単一solidの出力を推奨します。基本検査の対象は離散曲面の構文・接続・向き・幾何学統計です。自己交差や流体解析精度は保証しません。

[使用例Notebook](examples/notebooks/stl/example_stl.ipynb)、[出力方式の理論](docs/THEORY.md#compgeomによるstl出力)、[CRM-HSのSTL検証](examples/models/CRM-HS/validation/stl/README.md)を参照してください。

### CFD Meshによる表面格子生成

**注意：** OpenVSP 3.50.5では複雑な交差形状のCFD Meshにネイティブクラッシュ・格子不整合のリスクが確認されている。外部CFD格子生成には前節のCompGeom STL出力を優先して検討する。

OpenVSP 3.50.5の `ComputeCFDMesh()` を別プロセスで実行し、交差処理済みのASCII STLを生成します。入力VSP3と親プロセスのロード済みモデルは変更しません。

```python
from openvsppy.geometry.AnalysisCFDMesh import vsp_cfd_mesh

regions, summary = vsp_cfd_mesh(
    "examples/models/CRM-HS/CRM-HS.vsp3",
    "results/cfd_mesh/CRM-HS.stl",
    geom_set=6,
    timeout=3600,
)
print(regions)
print(summary["Basic_Validation_Passed"])
```

格子長の既定値はモデル保存値、明示値はモデル単位の絶対長です。Multi-Solid STL、region別CSV、設定・検証JSON、ログを出力します。既存出力を上書きせず、失敗時は例外に示す作業ディレクトリに診断資料を残します。閉曲面・面の向き等を検査しますが、自己交差、外向き法線、元OMLとの距離、OpenFOAMでの利用可能性までは保証しません。CRM-HS全機の試行ではネイティブ異常終了を確認しました。

[使用例Notebook](examples/notebooks/cfd_mesh/example_cfd_mesh.ipynb)・[実装の背景](docs/THEORY.md#cfd-mesh)・[検証](docs/VERIFICATION.md) を参照してください。

### Geometry Analysisによる視認性解析

```python
from openvsppy.geometry.AnalysisVisibility import (
    vsp_from_point_visibility, vsp_look_at_visibility,
)
# vsp はロード済みの OpenVSP 3.50.5 API
boundaries, point_summary = vsp_from_point_visibility(vsp, (2.999, 0, 0), geom_set=3)

# Experimental: 信頼性を必要とする定量評価には使用しない
# surfaces, subsurfaces, tags, area_summary = vsp_look_at_visibility(vsp, 1, 0, geom_set=3)
```

点解析は Continuous モードの可視領域、面解析は指定方向の可視実面積・投影面積を返します。正面 −X を Azimuth=0°、+Y を+90°、上方 +Z を Elevation=+90° とします。ファン面の識別はモデル側で行い、対象 ID の欠損を遮蔽による面積0と混同しないでください。

**From Point Visibility は正式機能です。** 非対称モデルの6方向と正常終了時の5項目の状態復元をWindows/OpenVSP 3.50.5で確認しました。OpenVSP 3.50.5では直線流路の主要領域は理論と一致しましたが、極付近に偽可視領域が4個発生しました。全リングを保持し、微小領域や完全遮蔽の判定を保証しません。`Poly_Visible` は境界が可視領域を表すか遮蔽領域を表すかのフラグです。`Num_Polygons`、`Visible_Solid_Angle` のゼロ／非ゼロだけでも完全遮蔽を保証できない。

**WARNING: Look At Visibility は実験的機能（Experimental Feature）です。** 同じ低密度直線流路で正面0°のファン可視面積が0（理論π）、1°では3.017059（理論3.036874）となる誤判定を確認しました。信頼性を必要とする定量評価には使用しないでください。`verbose=0` を含む全呼び出しで標準エラー出力にWARNINGを出し、ネイティブ結果は改変しません。新しいOpenVSPでも再検証前には警告を解除しません。OpenVSP本体の修正、独自視認性計算、角度補正は行いません。

単純形状3種類と汎用軸対称ナセル（`Visibility_Nacelle.vsp3`）の計4種類のVSP3、[利用例Notebook](examples/notebooks/visibility/example_visibility.ipynb)を収録しています。ナセルはWindows/OpenVSP 3.50.5で生成・再読込・数値検査・外観確認済みのFineモデルをそのまま採用しました。単一Stackの前後 `TO_FACE` と `FanFace` タグを使用します。詳細は [Visibility models](examples/models/Visibility/README.md)、[VERIFICATION](docs/VERIFICATION.md)、[THEORY](docs/THEORY.md#visibility) を参照してください。

**多点From Point（ネイティブ定量精度未検証）**：対象面上の等面積点（NotebookではScrambled Sobol）で既存の単一点解析を逐次実行します。

```python
from openvsppy.geometry.AnalysisVisibility import (
    vsp_from_points_visibility, calc_visibility_area_fraction,
    plot_visibility_area_contour,
)
# points: 呼び出し側で生成した N×3 の自由空間側評価点
boundaries, samples = vsp_from_points_visibility(vsp, points, geom_set=3)
az, el, percent = calc_visibility_area_fraction(boundaries, samples, normal=(-1, 0, 0))
fig, ax = plot_visibility_area_contour(az, el, percent)
```

面積率は可視実面積/対象実面積の推定値です。任意の面積重み、0.5°既定の角度格子、穴を含む非ゼロwinding積算、任意の片面法線、保存・再開に対応します。64点を初期候補とし、評価点数による収束を確認してください。全点完了が集計の前提で、偽可視領域の補正は行いません。詳細とSobol生成例は[利用例Notebook](examples/notebooks/visibility/example_visibility.ipynb)を参照してください。

## 4. Notebookの利用

リポジトリルートで `jupyter lab` を起動し、`examples/notebooks/` の対象例を開きます。各Notebookは入力・パス・前提条件を確認し、上から順に実行してください。出力先や追加データが必要な例があります。

| 例 | 内容 |
|---|---|
| [visibility](examples/notebooks/visibility/) | 点の視認性、多点面積率コンター、実験的な面視認性、Engine Representation |
| [stl](examples/notebooks/stl/) | CompGeomによる交差処理済みSTL、CRM-HS推奨分割設定 |
| [comp_geom](examples/notebooks/comp_geom/) | 表面積・体積、単体・和集合・積集合・差集合・XOR |
| [component_forces](examples/notebooks/component_forces/) | 全機・Geom別6分力、ステディ安定微係数、ADB集約 |
| [trimmed_polar](examples/notebooks/trimmed_polar/) | 縦トリム・滑空ポーラー |
| [trimmed_ground_effect](examples/notebooks/trimmed_ground_effect/) | 地面効果 |
| [turn-maneuver](examples/notebooks/turn-maneuver/) | 定常旋回、ラダー応答、横風突風 |
| [vv_gamma_chart](examples/notebooks/vv_gamma_chart/) | [チャート描画](examples/notebooks/vv_gamma_chart/plot_vv_gamma_chart.ipynb)・[計算例](examples/notebooks/vv_gamma_chart/test_vv_gamma_chart.ipynb) |
| [wake_convergence](examples/notebooks/wake_convergence/) | Wake反復・後流節点の感度 |
| [mesh_equalization](examples/notebooks/mesh_equalization/) | メッシュ分割調整 |
| [view_capture](examples/notebooks/view_capture/) | VSP3撮影、動画、ADB圧力分布 |

## 5. サンプルモデル

[NASA High-Speed CRM（CRM-HS）](examples/models/CRM-HS/README.md)には、公式CADを基に作成した編集可能なOpenVSPモデルを2形態収録しています。

| モデル | 構成 |
|---|---|
| [CRM-HS.vsp3](examples/models/CRM-HS/CRM-HS.vsp3) | NASA DPW4 v04形態（6 Geom・105 XSec） |
| [CRM-HS-VT.vsp3](examples/models/CRM-HS/CRM-HS-VT.vsp3) | 上記形態にONERAの垂直尾翼を追加（7 Geom・109 XSec） |

いずれも幾何形状のサンプルです。垂直尾翼付きモデルは全機統合検証に合格していますが、翼端キャップの局所形状誤差は設定公差を超過しています。両形態のVSPAERO実行可能性と空力予測精度は未検証です。仕様と検証結果は[モデルの説明](examples/models/CRM-HS/README.md)を参照してください。

## 6. 利用上の注意・詳細資料

解析結果は、形状、基準量、座標系、メッシュ、Wake、操縦舵面、物理モデルの仮定に依存します。計算の正常終了、ファイルの整合性、数値収束、物理的な予測精度を個別に評価してください。本ツール単独で実機安全性や耐空性を保証しません。

一部の文書には過去の開発ベースに由来する未収録機能の記述が残っています。実装状況は現行コードと[開発・リリース管理方針](docs/DEVELOPMENT.md#開発ベース統合リリース管理方針)で確認してください。

- [開発・テスト実行手順](docs/DEVELOPMENT.md)
- [CADからOpenVSPモデルを構築する方法](docs/CAD_TO_VSP.md)
- [航空工学モデル・数式・適用範囲](docs/THEORY.md)
- [コンポーネント別6分力とADBの仕様](docs/component_forces.md)
- [V&V実績・再現手順・未検証事項](docs/VERIFICATION.md)

このリポジトリには現時点でルートの `LICENSE` がありません。権利・再配布条件は別途確認してください。第三者由来のモデル、フライトマニュアル、エアフォイルなどには個別の利用条件が適用される場合があります。
