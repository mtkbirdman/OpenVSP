# OpenVSP / VSPAERO Python解析ツール

OpenVSP / VSPAEROをPythonから利用し、航空機の空力解析・飛行力学解析・形状生成・可視化を行うリポジトリです。解析コード、Notebook、サンプルモデル、テストを収録しています。

OpenVSP本体の配布物ではありません。必要な機能に応じて、OpenVSP本体・互換性のあるPython API・VSPAERO実行ファイルを別途用意してください。

**開発ベース・統合に関する注意（v20261128.6）:** 本版は実際のGitリポジトリを基準とした統合版です。旧開発ベース由来の未収録機能・ファイルの説明が一部残っています。現行コードを優先し、[開発ベース・統合・リリース管理方針](docs/DEVELOPMENT.md#開発ベース統合リリース管理方針) と既知の文書差を確認してください。

## 1. できること

| 分野 | 機能 |
|---|---|
| 空力解析 | 迎角・Mach・Reynolds数のSweep、安定微係数、コンポーネント別6分力、地面効果 |
| 飛行性能・飛行力学 | 寄生抗力補正、縦トリム、定常旋回、ラダー応答、横風突風、Vv–Gamma Chart |
| 形状・メッシュ | CST翼型、翼たわみ・上反角、メッシュ分割の調整、CompGeom（表面積・体積）、視認性解析（点、面は実験的） |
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

上記Pythonライブラリの導入は不足している場合のみ必要です。OpenVSP APIは別途導入し、ネイティブ解析の前に確認します。

```powershell
python -c "import openvsp as vsp; print(vsp.GetVSPVersion())"
$env:VSPAERO_BINARY = 'C:\path\to\vspaero.exe'
```

`pip install -e .` は必須ではありません。Notebookは原則として先頭セルで `src/` をインポート可能にします。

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

### コンポーネント解析の付加出力（v20261130.0）

v20261130.2では、公式VSPAERO 7.2.2の定常Group後流力の反復初期化漏れに対し、確認済みバイナリとネイティブ反復履歴に基づく数理補正を追加しました。表面荷重・粘性力・モーメント・生ファイルは変更せず、補正後も従来の荷重検証を行います。`groups.attrs['WakeForceCorrection']` で適用状況を確認できます。未確認バイナリの混入は自動補正しません。

**既知のソルバー制約（v20261130.4 文書更新）:** OpenVSP 3.50.5 / VSPAERO 7.2.2には、前縁Edgeの探索に失敗すると未初期化の `LE_Edge_` を参照し得る欠陥があります。G103A由来Mixedメッシュでの粘性荷重の実行間非再現性は、保存データとソース調査によりこの欠陥との強い関連が示されました。間欠的なアクセス違反との因果関係は未確定です。公式ソルバーは無改修で利用し、粘性荷重の独自補正は行いません。正常終了・荷重総和の一致は粘性荷重の物理的妥当性を保証せず、観測された実行間差も真値に対する誤差上限ではありません。v20261130.2のWindows最終統合検証は154/156合格（新規後流補正8/8、G103A VSP3統合3/3、既存の独立実行間比較2件不合格）。不合格を保持したまま残存リスクを受容します。詳細は [コンポーネント解析仕様](docs/component_forces.md#公式ソルバーの既知の制約) と [検証記録](docs/VERIFICATION.md) を参照してください。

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

**From Point Visibility は正式機能です。** 非対称モデルの6方向と正常終了時の5項目の状態復元をWindows/OpenVSP 3.50.5で確認しました。 OpenVSP 3.50.5では直線流路の主要領域は理論と一致しましたが、極付近に偽可視領域が4個発生しました。全リングを保持し、微小領域や完全遮蔽の判定を保証しません。`Poly_Visible` は境界が可視領域を表すか遮蔽領域を表すかのフラグであり、可視領域の存在判定ではない。`Num_Polygons`、`Visible_Solid_Angle` のゼロ／非ゼロだけでも完全遮蔽を保証できない。

**WARNING: Look At Visibility は実験的機能（Experimental Feature）です。** 同じ低密度直線流路で正面0°のファン可視面積が0（理論π）、1°では3.017059（理論3.036874）となる誤判定を確認しました。信頼性を必要とする定量評価には使用しないでください。`verbose=0` を含む全呼び出しで標準エラー出力にWARNINGを出し、ネイティブ結果は改変しません。新しいOpenVSPでも再検証前には警告を解除しません。OpenVSP本体の修正、独自視認性計算、角度補正は行いません。

単純形状3種類と汎用軸対称ナセル（`Visibility_Nacelle.vsp3`）の計4種類のVSP3、[利用例Notebook](examples/notebooks/visibility/example_visibility.ipynb)を収録しています。ナセルはWindows/OpenVSP 3.50.5で生成・再読込・数値検査・外観確認済みのFineモデルをそのまま採用しました。単一Stackの前後 `TO_FACE` と `FanFace` タグを使用します。旧一時診断・モデル生成スクリプトは撤去済みです。v20261201.2では多点積分用の恒久テストを新設しました。詳細は [Visibility models](examples/models/Visibility/README.md)、[VERIFICATION](docs/VERIFICATION.md)、[THEORY](docs/THEORY.md#visibility) を参照してください。

**多点From Point（v20261201.2、新規・ネイティブ定量精度未検証）**：対象面上の等面積点（NotebookではScrambled Sobol）で既存の単一点解析を逐次実行します。角度方向のSweepやLook Atは不要です。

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

面積率は可視実面積/対象実面積の推定値です。任意の面積重み、0.5°既定の角度格子、穴を含む非ゼロwinding積算、任意の片面法線、保存・再開に対応します。中心点の解析は不要です。64点は初期候補であって精度保証ではありません。全点完了が集計の前提で、偽可視領域の補正は行いません。詳細とSobol生成例は[利用例Notebook](examples/notebooks/visibility/example_visibility.ipynb)を参照してください。

## 4. Notebookの利用

リポジトリルートで `jupyter lab` を起動し、`examples/notebooks/` の対象例を開きます。各Notebookは入力・パス・前提条件を確認し、上から順に実行してください。出力先や追加データが必要な例があります。

| 例 | 内容 |
|---|---|
| [visibility](examples/notebooks/visibility/) | 点の視認性、多点面積率コンター、実験的な面視認性、Engine Representation |
| [comp_geom](examples/notebooks/comp_geom/) | 表面積・体積、単体・和集合・積集合・差集合・XOR |
| [component_forces](examples/notebooks/component_forces/) | 全機・Geom別6分力、ステディ安定微係数、ADB集約 |
| [trimmed_polar](examples/notebooks/trimmed_polar/) | 縦トリム・滑空ポーラー |
| [trimmed_ground_effect](examples/notebooks/trimmed_ground_effect/) | 地面効果 |
| [turn-maneuver](examples/notebooks/turn-maneuver/) | 定常旋回、ラダー応答、横風突風 |
| [vv_gamma_chart](examples/notebooks/vv_gamma_chart/) | [Sweep](examples/notebooks/vv_gamma_chart/run_vv_gamma_sweep.ipynb) と後処理・応答曲面 |
| [wake_convergence](examples/notebooks/wake_convergence/) | Wake反復・後流節点の感度 |
| [mesh_equalization](examples/notebooks/mesh_equalization/) | メッシュ分割調整 |
| [view_capture](examples/notebooks/view_capture/) | VSP3撮影、動画、ADB圧力分布 |

## 5. 利用上の注意・詳細資料

- [NASA High-Speed CRM全機モデル生成の実装仕様・独立生成／再開CLI（v20261202.2、自動フィッティング＋設計意図の二段階、ネイティブ未検証）](docs/CRM_HS.md)


解析結果は、形状、基準量、座標系、メッシュ、Wake、操縦舵面、物理モデルの仮定に依存します。ソルバー正常終了・ファイルの整合性・数値収束・実際の予測精度は別の事項です。本ツール単独で実機安全性や耐空性を保証しません。

- [開発・テスト実行手順](docs/DEVELOPMENT.md)
- [航空工学モデル・数式・適用範囲](docs/THEORY.md)
- [コンポーネント別6分力とADBの仕様](docs/component_forces.md)
- [V&V実績・再現手順・未検証事項](docs/VERIFICATION.md)

このリポジトリには現時点でルートの `LICENSE` がありません。権利・再配布条件は別途確認してください。第三者由来のモデル、フライトマニュアル、エアフォイルなどには個別の利用条件が適用される場合があります。


## v20261202.5 — Design Intent 追加検討

基本胴体13、独立Fairing13、ナセル14（N2維持）、パイロン9断面、全機86断面。元のCAD自動フィッティングデータを変更せず、手動調整を更新。パイロンのBlending OFF・既定FILE_AIRFOIL側面のソース準拠再構成を追加した。Capsと厳密な全機交差は未検証。詳細は `examples/models/CRM-HS/validation/offline_skinning_v20261202.5/README.md`。正式受入はNOT_VERIFIED。旧版のPowerShellハッシュ照合はそのまま使用不可。


## v20261202.6 — Design Intent 追加検討

基本胴体14、独立Fairing15、ナセル14（N2維持）、パイロン13断面、全機93断面/6 Geom。B8/F14/P14を次回ネイティブ検証候補とする。自動フィッティングの初期データは不変。旧版と同じソース準拠側面再構成による順方向RMSは胴体7.949、Fairing6.402、パイロン6.677 mm。限定逆方向は7.953/8.291/37.554 mm、パイロンの露出点のみ6.967 mm（接合点を除外した正式合格ではない）。新規ネイティブ生成、キャップ、厳密な交差・解析適合性は未検証。詳細は `examples/models/CRM-HS/validation/offline_skinning_v20261202.6/README.md`。正式受入NOT_VERIFIED。

## v20261202.7 — パイロン終端・接合の追加検討

FLATキャップの旧ネイティブ曲面再現を確認。P20は後方下端の実測2断面を追加し、上端を40 mm延長する次回ネイティブ検証候補（パイロン15断面、全機95断面/6 Geom）。B8/F14/N2と自動フィッティングデータは不変。パイロンは全曲面順方向RMS 6.559 mm、新規500点逆方向は未達。サンプリング閉曲面で材料重なりと上端埋没を診断したが、厳密なBoolean・新規ネイティブ生成・解析適合性は未検証。詳細: `examples/models/CRM-HS/validation/offline_skinning_v20261202.7/README.md`。NOT_VERIFIED。

## v20261202.8 — 実測データ再分類・局所調整

距離ベース頂点結合と有限三角形距離判定によりv7実測データを再分類。全10サンプリング閉殻True、逆方向3,000点のunknown=0。Fairing逆方向RMS 5.999 mm、パイロン14.737 mm。基本胴体B12（16断面、x=60.4/63.45）、パイロンP26（17断面、z=4.25/4.34）を次回候補とする。全機99断面/6 Geom。オフライン順方向RMS 6.997/4.770 mm、局所逆方向RMS 8.322/7.961 mm。その他4部品、初期フィッティング、既存正式VSP3は不変。新候補の全域逆方向・ネイティブ・VSPAERO適合性は未検証。独自CFD Mesh/STL検証は対象外に変更（上流APIは維持）。詳細は `examples/models/CRM-HS/validation/offline_skinning_v20261202.8/README.md`。NOT_VERIFIED。

## v20261202.9 — 幾何形状の完成候補

主翼W28（28断面）・パイロンP27（20断面）をDesign Intentに組み込み、B12/F14/N2/水平尾翼は維持。6 Geom・104 XSec。公式STEPに対する追加評価、独立翼側面・ROUND_END_CAP再構成、接合領域の隣接投影候補・露出サンプル探索を追加。初期data・正式VSP3・既存空力出力は不変。外形診断は参考指標と厳密な外部包絡面を区別し、自動昇格しない。新規Windowsネイティブ検証は未実施。VSPAERO実行・空力妥当性は今回のスコープ外。詳細は `examples/models/CRM-HS/validation/offline_skinning_v20261202.9/README.md` および同版Native Verificationキット。NOT_VERIFIED。

### v20261202.10 geometry release candidate

P28 (21 pylon XSecs; 105 total) replaces only the P27 upper ribs at Z=4.250, 4.335 and 4.360 m with 4.260, 4.320, 4.338 and 4.343 m. W28 and all other design geometry remain unchanged. The v9 validation Hotfix is retained. The new pylon CAD holdout includes known lower-region review points. After native geometry diagnostics, the verification kit produces a separate saved/reloaded equal-tess candidate with Main Wing reference Tess_W=33, using the existing equalization API. Fixed-UV invariance and post-equalization CompGeom are checked independently. Formal acceptance remains NOT_VERIFIED; legacy sample and aerodynamic artifacts are retained until explicit promotion.
