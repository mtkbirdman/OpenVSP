# 開発・テスト実行手順

利用開始は [README](../README.md)、数学モデルと制約は [THEORY.md](THEORY.md)、検証実績は [VERIFICATION.md](VERIFICATION.md) を参照する。

## リポジトリ構成

```text
src/openvsppy/
  core/            共通処理・ISA
  geometry/        CST等の形状関数・CompGeom
  vspaero/         解析API、メッシュ、stab、コンポーネント荷重
  aerodynamics/    飛行性能、飛行力学、Vv–Gamma
  visualization/   OpenVSP撮影とADB可視化
examples/models/  解析モデル・付属データ
examples/notebooks/  実行例
 tests/           機能別の回帰試験・固定fixture
 tools/           ネイティブ試験の隔離実行・数値検証
 docs/            最新仕様・理論・V&V
```

解析・実行中間ファイル、キャッシュ、生成画像、ネイティブログは原則Git管理外とする。公式のC++ソース・ビルド済みバイナリを同梱しない。`tests/fixtures/` の必要な固定データは例外。

## 開発時のテスト

リポジトリルートで `python -m pytest -q -rs`。`conftest.py` がチェックアウトのsrcを追加するため、editable installは不要。デフォルトはOpenVSP API、VSPAERO、GUIを必要とするマーカーの試験を選択しない。マーカーを明示した試験は必要環境がなければ失敗する場合がある。FFmpegを使う動画試験は利用可能性に依存する。

| 分類 | コマンド |
|---|---|
| オフライン | `python -m pytest -q` |
| 公式CLI | `python -m pytest -q -m native_solver` |
| Python API | `python -m pytest -q -m native_openvsp` |
| API経由VSPAERO | `python -m pytest -q -m native_vspaero` |
| GUI | `python -m pytest -q -m gui` |

個別機能のテストファイルを指定して実行できる。例: `python -m pytest -q tests/test_cst.py`。関連する異常系は機能別ファイルにまとめる。監査番号でテストを分けない。独立理論・保存則・公開契約を期待値とし、内部呼出回数などは必要な仕様である場合のみ固定する。

### ネイティブテストの隔離実行

```powershell
$env:VSPAERO_BINARY = 'C:\path\to\vspaero.exe'
python tools/run_native_pytest.py --marker all-native --list-only
python tools/run_native_pytest.py --marker native_openvsp --timeout 600
python tools/run_native_pytest.py --marker native_vspaero --timeout 3600
python tools/run_native_pytest.py --marker native_solver --timeout 240
python tools/run_native_pytest.py --marker gui --timeout 300
```

`all-native` はAPIとCLIの集合（GUIは別）。各pytestノードを別プロセスで実行し、クラッシュやタイムアウトの影響を分離する。各試験のJUnit XMLからSKIPPED（xfailを含む）をPASSEDと区別し、欠落したレポートも合格扱いしない。実行ログ・JUnit XML・JSONサマリーは `native_test_results/` に保存する。試験数は固定しない。収集だけ行う `--list-only` は環境確認に利用できる。

### Fixture・検証ツール

- `tests/fixtures/SampleGlider_native_3.50.5.stab`: 既存の3舵面付きネイティブ結果。stabパーサーと飛行力学の試験入力。詳細な元計算条件・収束性は保証しない。
- `tests/fixtures/Smoke_native_3.50.5_no_controls.stab`: 公式7.2.2で `vspaero -omp 4 -stab smoke`、WakeIters=1として得た舵面なしの出力。形式検査用。
- `tests/fixtures/native_solver_smoke/`: G103A由来の準備済み混在メッシュ・vkey・設定・csf。CLIとGroup Polar/ADBの結合試験で使用する。実機性能の基準データではない。
- `tests/_fixtures.py`: 合成ADB v3の独立バイナリ生成。テスト用に破損させる場合も生成側でオフセットを記録する。
- `tools/verification_mesh.py`: 純VLMの平板・純Panelの閉表面メッシュ生成をCLI検証と共用する。

共通fixtureは `conftest.py`、実際に複数箇所で使う小さなヘルパーのみ共通化する。テストモジュール同士を直接importしない。ソルバー試験は一時ディレクトリへ入力をコピーし、元の解析モデルを変更しない。

### 数値検証スクリプト

`tools/run_vspaero_verification.py --solver <path> --study <name>` は標準出力に結果を出す。`mesh-wake`、`normalization`、`iteration`、`sphere` を個別に選択可能。旧オプション `phase5` と `round4` も別名として受理する。旧ファイル名 `run_audit_phase5_sensitivity.py` は廃止したため新しいパスを使用すること。モデルの収束性や不確かさは [VERIFICATION.md](VERIFICATION.md) の手順・結果と区別して判断する。

## Vv–Gamma Sweepのケース管理

`run_vv_wtip_stability_sweep()` は新しい出力ディレクトリを要求し、ケース名の小数5桁丸めによる衝突を開始前に拒否する。期待するファイル名を使用し、stabの完全性と飛行条件を照合する。既存Sweep CSVを原子的に更新し、base/model/setup/stabのSHA-256を記録する。追跡情報のない旧ケースは未確認であり、自動再開は行わない。利用例は [run_vv_gamma_sweep.ipynb](../examples/notebooks/vv_gamma_chart/run_vv_gamma_sweep.ipynb)。

## Vv–Gammaの後処理・応答曲面

```python
surface = build_vv_gamma_response_surface(
    results, 'turn_trim_Omega', required_flags=('passed', 'turn_trim_passed'))
```

`required_flags` は標準条件への追加であり、既知の失敗を上書きしない。明示Trueはboolまたは大小文字・前後空白を正規化した文字列true。数値1、0、NaN、pd.NA、None、False、未知文字列は不成功。外部のフラグなし一般点群は互換性のため数値検査で使用可能だが、解析成立を保証しない。標準の解析固有指標は必要フラグがなければエラー。`aero_postprocess_passed` と `sixdof_integration_success` を使用する。旧 `sixdof_success`（目標角到達）と `postprocess_passed` の意味を変更しない。

| 指標 | 追加条件 |
|---|---|
| 共通の形状・静安定・簡略指標、crosswind_gust_roll_index(_abs) | aero_postprocess_passed（旧表ではpostprocess_passed） |
| turn_trim_* | turn_trim_passed |
| rudder_limit_turn_negative_*/positive_* | 対応する側のpassed |
| その他rudder_limit_turn_* | rudder_limit_turn_passedとrudder_limit_turn_complete |
| sixdof_t_reach、dt_reach、roll_response_phi_rate(_per_delta_r)、finite_time_roll_index | sixdof_roll_response_reached、および新しい積分フラグがある場合はその成功 |
| その他sixdof_* | sixdof_integration_success |
| 動的crosswind_gust_* | crosswind_gust_success。終了時・最大/ピーク等にはcrosswind_gust_completedも要求 |
| 独自指標 | postprocess_passedがある場合はその成功、および明示指定条件 |

`passed` と `vspaero_passed` が存在する場合は常に両方を検査。新しいフラグがない旧CSVで有限時間6DOF指標を利用するには後処理の再実行が必要。共通の解析が成功し、その後の独立解析に失敗した場合、共通指標の有限な値は使用できる。未計算の個別解析を成功とはみなさない。補間座標が同一で応答値も同一の点は重複除去、応答値が相違すれば拒否。既存のgriddataとpoints_only、fallbackを維持。補間結果は検証済み設計領域ではない。失敗点の除外はその周囲の補間領域の妥当性を証明しない。

## 形状画像とアニメーション

OpenVSPの静止画・動画には対応GUI環境が必要。`common_zoom` を指定すると全投影・全フレームのAdjustView/Zoomを固定する（1e-6～10、`fit_to_content` との併用不可）。自動共通縮尺の選定はしない。中心位置と切れは利用者が確認する。ADBからのCp画像は別経路であり、[component_forces.md](component_forces.md) を参照。

## 更新・リリース

本体機能を変更した場合は対応する機能の回帰試験、関連するネイティブ試験、現行仕様・制約を更新する。実行できない検証は未検証と明記する。過去の監査報告・開発履歴はGitまたは既存配布ZIPで保持し、現行仕様へ重複追記しない。整理版では `test_vv_gamma_chart.ipynb` を `run_vv_gamma_sweep.ipynb` に改名し、汎用の `tree.ipynb` を除去した。旧版のNotebookやスクリプトへの参照は新しいパスに更新する。

### ステディ安定微係数の実装

`vspaero/VSPAEROADB.py` にバイナリ読込・結合を共通化し、圧力可視化の従来のimport先は維持する。渦辺力は必要な場合だけ保持する。`VSPAEROComponentStability.py` はケース対応・荷重集計・微係数・保存処理、`VSPAEROComponentForces.py` は公開APIと既存Sweepとの準備共通処理を担当する。`VSPAEROStab.py` の `perturbations` に公式Case表のDelta/Unitsを保持する。標準ソルバーの変更、バイナリ同梱、実行中のファイル回収は不要。

`python -m pytest -q tests/test_vspaero_component_stability.py` は数式・入力検証、`python -m pytest -q -m native_solver tests/test_vspaero_component_stability.py` は実行環境を用いた試験。`VSPAERO_BINARY` を公式7.2.2実行ファイルへ設定する。

保存読込では摂動ケース再構成による風軸整合、共通の収束メタデータ検査、観測モーメント差を確認する。実行時はADBの実操舵角も読み込み、公式ソルバーの代入規約と照合する。航空工学的感度調査は `python tools/run_vspaero_verification.py --solver <path> --study stability` としてpytestとは分離する。


### CompGeomの実装

`geometry/AnalysisCompGeom.py` の公開関数 `vsp_comp_geom(vsp, geom_set=None, *, geom_ids=None, verbose=1)` はロード済みモデルを使用する。`ComputeCompGeom(set, False, 0)` を呼び、呼出前のResults数と新規 `Mesh_GeomID` を照合する。`components, summary` を返す。既存 `core/util.py` の `suppress_stdout()` を使用するが、C++側の標準出力はPythonのstdout差替えで抑制できない場合がある。

Geom ID指定時は既存の `SET_FIRST_USER` を一時利用する（所属を復元し、Set名や個数は変更しない）。`finally` で新規MeshGeom・新規Comp_Geom Resultsのみを削除し、元のSet所属・SET_SHOWN・VehicleのExportFlagグループ内の `CompGeom_TXT_Export` / `CompGeom_CSV_Export` を復元する。他のResultsは削除しない。GUIのActive Geom選択は公開APIで取得・復元できないため対象外。ネイティブプロセスのクラッシュ、並行操作、復元API自体の失敗は保護対象外。解析対象のSetが空、必須Resultsが欠損、配列長が不整合、面積・体積に非有限値がある場合は例外とする。負体積は一律に拒否しない。

```powershell
python -m pytest -q tests/test_comp_geom.py
python -m pytest -q -m native_openvsp tests/test_comp_geom.py
```

ネイティブ試験は既存fixtureを使い、VSPAEROなしで実行する。合成STL球はFibonacci点群とConvexHullで作成し、解析解に対する事前の精度目標を検査する。G103Aは機能試験。数値結果が未確認の状態では精度を保証しない。Notebookは `examples/notebooks/comp_geom/example_comp_geom.ipynb`。
