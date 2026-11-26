# OpenVSP / VSPAERO Python解析ツール

OpenVSP / VSPAEROをPythonから利用し、航空機の空力解析・飛行力学解析・可視化を行うリポジトリです。解析コード、Notebook、サンプルモデル、テストを収録しています。

> **対象と制約**：このリポジトリはOpenVSP本体の配布物ではありません。OpenVSP本体、互換性のあるPython API、VSPAERO実行ファイルは必要な機能に応じて別途用意してください。解析結果の妥当性は個別に検証してください。

## 1. 主な機能

| 分野 | 機能 | 主な実装 |
|---|---|---|
| VSPAERO解析 | 迎角・Mach数・Reynolds数のSweep、コンポーネント別6分力、縦トリム、地面効果、安定微係数 | `src/openvsppy/vspaero/` |
| 空力・飛行力学 | 寄生抗力補正、定常旋回トリム、ラダー応答、横風突風の6自由度応答 | `src/openvsppy/aerodynamics/` |
| メッシュ | 3次元エッジ長に基づくVSPAEROメッシュ分割の調整 | `src/openvsppy/vspaero/VSPAEROMesh.py` |
| 可視化 | `.vsp3`の複数方向撮影、VSPAERO ADBの圧力分布4面図、GIF・MP4アニメーション | `src/openvsppy/visualization/` |

解析モデル・Notebook・設定例は`examples/`、回帰テストに必要な固定データは`tests/fixtures/`で管理します。

## 2. 動作環境

- **Python**：`pyproject.toml`の指定は3.10以上。ただし、OpenVSP Python APIを使用する場合は、**インストールされたOpenVSP 3.50.5 APIのビルド対象Pythonと互換性のある環境**が必要です。Pythonのバージョンだけでは共有ライブラリの動作まで保証されません。
- **OpenVSP / VSPAERO**：ネイティブテストは3.50.5を対象としています。オフラインテストの一部はOpenVSPなしで実行できます。
- **主なPythonライブラリ**：NumPy、pandas、SciPy、Matplotlib。撮影・動画関連機能にはPillow、imageio-ffmpeg、NotebookにはJupyterが必要です。
- **実行環境**：以下はWindows PowerShellの例です。パスとConda環境名は利用環境に合わせてください。

公式情報：[OpenVSP](https://openvsp.org/)／[Python APIリファレンス](https://openvsp.org/pyapi_docs/latest/)／[ドキュメント](https://openvsp.org/docs.shtml)

### 既存リポジトリからの起動

```powershell
# 自分のリポジトリルートへ移動（実際のパスへ変更）
$repo = 'C:\path\to\OpenVSP'
Set-Location $repo
conda activate vsppytools.3.50.5
$env:PYTHONPATH = (Resolve-Path '.\src').Path

python -m pytest -q -rs
```

環境に合わせて依存ライブラリを追加する場合の例：

```powershell
python -m pip install numpy pandas scipy matplotlib pillow imageio-ffmpeg jupyter pytest
```

`pip install -e .`は必須ではありません。直接`src/`を`PYTHONPATH`へ追加できます。Notebookは先頭セルでチェックアウトの`src/`を`sys.path`に追加します。

OpenVSP APIの利用前には、対応する環境で次を確認してください。

```powershell
python -c "import openvsp as vsp; print(vsp.GetVSPVersion())"
```

### コンポーネント別6分力（VSPAERO 3.50.5）

公式ソルバーを変更せず、全機定常解析を飛行条件ごとに実行し、Geom別の荷重を集約します。既存の `vsp_sweep()` は従来どおり使用できます。

```python
from openvsppy.vspaero.VSPAEROComponentForces import vsp_component_sweep

polar, group_polar = vsp_component_sweep(
    "examples/models/G103A/G103A.vsp3",
    alpha=[0., 2., 4.], mach=0.0857, reynolds=[2.12e6],
    beta=0., ncpu=4, output_dir="results/G103A_component",
)
print(polar[["AoA", "CFxtot", "CFytot", "CFztot", "CMxtot", "CMytot", "CMztot"]])
print(group_polar[["AoA", "GroupID", "CLtot", "CMiy"]])
```

- 保存先は未作成のディレクトリを指定します。入力モデルは変更しませんが、OpenVSP APIのロード済みモデルは置き換わります。
- `vspaero_binary` または環境変数 `VSPAERO_BINARY` で公式3.50.5の実行ファイルを指定できます。VSP3からの入力準備には対応するOpenVSP Python APIが必要です。準備済み `.vspgeom` / `.vkey` / `.vspaero` からは `run_component_sweep()` を使用でき、OpenVSP APIは不要です。
- `.polar` は全機係数、`.group.polar` はGeom別係数です。集約済み `.adb` / `.adb.cases` は既存のADB可視化機能で利用できます。Reynolds数Sweep時のADB・履歴・LODは最初のReynolds条件を保存します。ケース別CLIの独立解であり、標準Sweepの解再利用とは異なります。
- `.group.polar` の `_O` 付きモーメント係数は原点基準です。`CMix`、`CMiy`、`CMiz` は全機の `XYZcg` 基準に移送した非粘性係数です。粘性・合計モーメントを一般にCG基準へ厳密に移送できないため、原点基準の値のみ出力します。全機基準量を使用します。これらは無次元係数です。
- 半機対称・非定常・回転翼・地面効果は対象外です。舵面付き、純VLM・純Panelなどは個別のネイティブV&Vが必要です。残差未収束は警告およびヘッダーに記録します。加算不整合・欠落等では停止し、診断用作業領域を残します。`keep_intermediate_files=True` で成功時にも中間データを保存できます。

保存済みグループPolarの読込は `read_group_polar(path)`、独立したADBの結合は `openvsppy.visualization.VSPAEROCpViewCapture.merge_adb_files(paths, output_path)` を使用します。サンプルは `examples/notebooks/component_forces/example_component_forces.ipynb` を参照してください。

**v20261126.0 検証結果**：オフライン回帰試験は50件合格（ネイティブ等15件は選択外）。添付の公式3.50.5ソースから改変せずにLinux用スタンドアロンソルバーをビルドし、混在モデルの既存fixtureで2迎角×2 Reynolds数、横滑り角1°の4ケースを実行しました。16グループ行、2 ADBケース、力とCG基準非粘性モーメントの総和、標準単一点解析との係数およびCp一致、出力の集約・中間ファイル削除を確認しました（追加ネイティブテスト1件合格）。ただし短時間の試験設定（WakeIters=1）では全4ケースで非線形残差閾値未達です。これは出力処理の検証であって収束・空力予測精度の検証ではありません。OpenVSP Python APIを利用するVSP3入力試験、Notebookの実行、公式Viewer表示、純VLM・純Panel・舵面偏向、Windows環境、標準複数条件Sweep全体との数値等価性は未検証です。ソルバーのビルド成果物は配布ZIPに含めません。


## 3. ディレクトリ構成

```text
OpenVSP/
├── README.md
├── pyproject.toml              # パッケージ・pytest設定
├── src/openvsppy/
│   ├── core/                   # 共通ユーティリティ・大気モデル
│   ├── geometry/               # 形状関数
│   ├── vspaero/                # 解析API・メッシュ・安定微係数
│   ├── aerodynamics/           # 飛行力学・抗力補正・設計計算
│   └── visualization/          # OpenVSPの撮影・画像処理
├── examples/
│   ├── models/                 # 解析モデルと付属データ
│   └── notebooks/              # 解析・可視化の実行例
├── tests/                      # オフライン・ネイティブ・GUIテスト
│   └── fixtures/               # テストに必要な固定データ
├── tools/
│   └── run_native_pytest.py    # ネイティブテストの隔離実行
└── tree.ipynb                  # ディレクトリ構成の確認用Notebook
```

`.gitignore`の対象となる解析結果、Notebook生成物、旧VV実行データなどは通常のGitコミットに含めません。必要なテストfixtureのみを収録しています。

## 4. Python APIとNotebookの使用例

リポジトリルートで`src/`がインポート可能な状態から利用します。

```python
from openvsppy.vspaero.VSPAEROMesh import equalize_vspaero_tessellation

report = equalize_vspaero_tessellation(
    input_vsp3_path="examples/models/G103A/G103A.vsp3",
    output_vsp3_path="results/G103A.equalized.vsp3",
    reference_wing_name="WingGeom",
    reference_tess_w=65,
)
print(report[["geom_name", "u_target_ratio", "w_target_ratio", "cap_target_ratio"]])
```

この例はOpenVSP Python APIと解析モデルを必要とします。実行前に`results/`などの保存先を作成してください。

主なNotebookは以下のとおりです。各Notebookの入力・前提条件を確認してください。

| ディレクトリ | 主題 |
|---|---|
| `trimmed_polar/` | 縦トリムを考慮したポーラー |
| `trimmed_ground_effect/` | 地面効果 |
| `turn-maneuver/` | 定常旋回・ラダー応答・横風突風 |
| `vv_gamma_chart/` | 垂直尾翼容積比・有効上反角の設計検討 |
| `wake_convergence/` | Wake反復・後流節点の感度 |
| `mesh_equalization/` | メッシュ分割の調整 |
| `view_capture/` | 多方向撮影・アニメーション |
| `component_forces/` | 全機・Geom別6分力とADB集約 |

これらは`examples/notebooks/`内にあります。一部のNotebookは実行結果や`.stab`など、ZIPに含まれない追加ファイルを必要とします。

### コンポーネント別6分力Sweep（OpenVSP 3.50.5）

公式VSPAEROを変更せず、全機流れ場の各Geomへの荷重帰属を取得します。`vsp_sweep()` は従来どおりResult IDを返します。コンポーネント別解析には別の公開関数を使用します。

```python
from openvsppy.vspaero.VSPAEROComponentForces import (
    vsp_component_sweep, read_group_polar,
)

polar, group_polar = vsp_component_sweep(
    "examples/models/G103A/G103A.vsp3",
    alpha=[0., 2., 4.], mach=[0.0857102], reynolds=[2.12e6],
    beta=[0.], ncpu=4, output_dir="results/G103A_component",
    # 必要時に vspaero_binary=r"C:\path\to\vspaero.exe" を指定
)
print(polar[["AoA", "CFxtot", "CFytot", "CFztot", "CMxtot", "CMytot", "CMztot"]])
print(group_polar.attrs["Groups"])
print(group_polar[["AoA", "GroupID", "CLtot", "CMiy"]])
# 再読込: group_polar = read_group_polar("results/G103A_component/G103A.group.polar")
```

- 保存先は**未作成の専用ディレクトリ**を指定します。解析前に入力VSP3をコピーし、元のファイルは変更しません。OpenVSP APIの現在のモデルは置き換わります。ネイティブAPIは同時に複数スレッドから使用しないでください。
- `.polar`（標準形式・全機6分力）と `.group.polar`（独自の空白区切り形式・Geom別6分力）が係数の最終成果物です。共通の `.vspgeom`、`.vkey`、`.vspaero`、必要に応じて `.csf`・ネイティブ `.taglist/.tag`、集約された `.history`、`.lod`、`.adb`、`.adb.cases` も保存します。正常終了後に `.groups` と `.group.N`、個別ケースの出力は削除します。異常終了時には診断用ディレクトリを保持します。
- `.group.polar` は `Beta Mach AoA Re/1e6 GroupID` と39個のソルバー係数、共通基準点へ移送した3個の非粘性モーメントの計47列です。Group 0は内部検証用です。`*_O` は原点基準で、`CMix/CMiy/CMiz` は `XYZcg` 基準です。全機基準面積・基準長を使用します。非揚力面粘性モデルの制約により、一般には粘性・合計モーメントの厳密なCG移送はできません。原点がCGの場合は生値が共通基準点の値です。
- ケースごとに公式CLIを実行するため、通常Sweepより時間がかかります。Reynolds数ごとに独立した解を求め、通常Sweepの解の再利用は行いません。標準出力の規模に合わせ、`.adb/.adb.cases/.history/.lod` は最初のReynolds数についてのみ保持します。全Reynolds条件の係数は両Polarに保存します。`UnconvergedCaseIDs` はPolar行順の1始まりの番号で、未収束の警告は加算整合性の合格とは別です。
- 初期対象は固定翼・全機メッシュ・定常・亜音速です。半機対称、Mode、地面効果、非定常、回転翼、推進用ADBレコード、特殊な追加出力などは対象外です。舵面偏向は追加V&Vが必要です（`.csf` のほかネイティブ `.ControlSurfaces.taglist` と `.tag` が必要）。対称コピーは元Geomに集約されます。実機性能の妥当性は別途検証してください。

既存の `.vspaero/.vspgeom/.vkey` がある場合は `run_component_sweep(model_base, output_dir, vspaero_binary=...)` を使用できます。この経路はOpenVSP Python APIを必要としません。`model_base` は拡張子を除いたパスです。`.vspaero` の4条件リストを使用し、非等間隔の指定も可能です。

ADB結合のみを行う場合は `openvsppy.visualization.VSPAEROCpViewCapture.merge_adb_files(adb_paths, output_path)` を使用します。同一の意味的共通ヘッダーを持つ定常Version 3 ADBだけを結合し、各ケースのバイナリを変更せずに保存します。対応する `.adb.cases` も同時に作成します。既存の `list_adb_cases()`、`read_adb_case()`、`capture_adb_cp_views()` をそのまま利用できます。

実装・検証の詳細は `docs/component_forces.md` を参照してください。

### VSPAERO圧力分布の4面図（ADBを直接読み込み）

`src/openvsppy/visualization/VSPAEROCpViewCapture.py` は、**OpenVSP 3.50.5で生成した定常Version 3の`.adb`**をPythonで読み込み、NumPyの正射影・Z-bufferとMatplotlibのAggバックエンドを使って圧力分布をPNGにします。OpenVSP GUI、`vspaero.exe`、Viewer、C++コンパイル、PyVista/VTKは不要です。

同じ場所に`Aircraft.adb.cases`が必要です。解析結果を再実行せず、ケース番号（**1始まり**）を選択できます。

```python
from openvsppy.visualization.VSPAEROCpViewCapture import (
    capture_adb_cp_views,
    list_adb_cases,
)

for item in list_adb_cases('Aircraft.adb'):
    print(item.index, item.mach, item.alpha_deg, item.beta_deg, item.comment)

capture_adb_cp_views(
    'Aircraft.adb',
    'Aircraft_Cp.png',
    case=1,
    size=(1600, 1200),
    cp_limits=(-1.5, 1.0),  # None: 表示対象の最小値・最大値から自動設定
    align_orthographic_views=True,
    reflect_symmetry='auto',
)
```

既定配置は以前の形状4面図と同じく、上面（機首下向き）／左側面（機首下向き）／正面／左鳥瞰です。直交投影図は共通の画素縮尺とモデル中心を使用し、鳥瞰図はセルに独立にフィットします。全ビューに共通のCpカラーバーを表示します。撮影方向・表示範囲・背景透過などは関数引数で変更できます。Notebook例は`examples/notebooks/view_capture/example_adb_cp_capture.ipynb`です。

**制約**：初期対応は、3.50.5のWriter/Viewerに整合するVersion 3、定常VLM/Panel、**ロータ・ノズルレコードのない**ADBです。非定常、古いVersion 3レイアウト、混在Thin/Thickの面単位の圧力意味の識別、舵面のViewer上の追加変形、Wake描画には対応しません。VLMは`Delta Cp`、Panelは`Cp`と表示しますが、混在モデルの意味は別途確認が必要です。対称モデルの反転はY=0の半機体を検出した場合に限定します。ビューの色はViewerのPer-Triangleカラーマップに基づきますが、Viewerの照明やアンチエイリアスを完全に再現するものではありません。

ソース参照：OpenVSP 3.50.5 `src/vsp_aero/Solver/VSP_Solver.C` の`WriteOutAerothermalDatabaseHeader/Geometry/Solution`と、`src/vsp_aero/Viewer/glviewer.C`の`LoadMeshData`、`UpdateMeshData`、`LoadExistingSolutionData`、`DrawShadedSolutionPerTri`、`percent_to_rgb`。

## 5. テスト

通常の回帰テストでは、OpenVSP API、VSPAERO、GUIを使用するテストは**選択対象外（DESELECTED）**です。解析環境なしで実行できる部分と、ネイティブ実行を伴う試験結果を区別してください。

```powershell
python -m pytest -q -rs
```

OpenVSP API、VSPAERO、GUIの実行が可能な環境では、必要な区分だけを明示的に選択します。

```powershell
$env:VSPAERO_BINARY = 'C:\OpenVSP-3.50.5\vspaero.exe'  # 実際のパスに変更
python tools/run_native_pytest.py --marker all-native --list-only
python tools/run_native_pytest.py --marker native_openvsp --timeout 600
python tools/run_native_pytest.py --marker native_vspaero --timeout 3600
python tools/run_native_pytest.py --marker native_solver --timeout 240
# GUI環境でのみ実行
python tools/run_native_pytest.py --marker gui --timeout 300
```

`tools/run_native_pytest.py`はネイティブ試験を別プロセスで隔離実行し、タイムアウト時に子プロセスも終了させます。結果はGit管理外の`native_test_results/`に保存します。自動試験で検査できた範囲と、実機による解析性能の検証範囲を混同しないでください。

## 6. 注意事項・ライセンス

- 解析値の妥当性は、形状・解析モード・座標系・基準量・重心・Control Surface Group、メッシュ・Wake条件、参照データおよび数値収束に依存します。
- `.stab`による線形モデルの外挿や、VSPAERO内蔵の寄生抗力と外部CD0補正の組合せには適用範囲上の制約があります。
- OpenVSP、Python API、VSPAEROの仕様はバージョンで異なる場合があります。
- このリポジトリには現時点でルートの`LICENSE`ファイルがありません。権利・再配布条件は別途確認してください。第三者由来のモデル、フライトマニュアル、エアフォイル等には個別の利用条件が適用される場合があります。
