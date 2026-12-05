# 開発・テスト実行手順

利用開始は [README](../README.md)、数学モデルと制約は [THEORY.md](THEORY.md)、検証実績は [VERIFICATION.md](VERIFICATION.md) を参照する。

## 開発ベース・統合・リリース管理方針

### 正規の開発ベース

- 正規の開発ベースは利用者の実際のGitリポジトリとする。旧配布ZIPやバージョン番号のみで開発ベースを判断しない。v20261128.6統合版は `OpenVSP.now.zip`（main、HEAD `13c9e1e294bb31c2fa19a0b0a1e8012a3eae8678`、未コミットのVisibility 12ファイル反映済み）を基準とする。Git履歴は利用者のリポジトリで保持する。
- 開発開始時に最新のリポジトリ内容を取得し、`git rev-parse HEAD`、`git status --short`、`git branch --show-current` で基準コミット・未コミット変更・ブランチを記録する。作業ツリーが変更済みの場合はその変更も開発ベースとして明示する。配布ZIPには基準コミット、変更範囲、検証結果を明記する。
- 同一バージョンでも内容が異なる場合がある。統合時は対象ファイルと元の内容を照合し、明示された変更だけを反映する。既存のソース・Notebook・テスト・ローカルコミットを無断で上書き、削除、巻き戻ししない。ZIPからの相対パスはアーカイブのエントリ名を基準に扱い、Windowsの短縮パスを含む絶対パスの文字数差を利用しない。
- 配布物は必要なGit管理ファイルと承認済み追加ファイルで構成し、`.git/`、キャッシュ、一時診断・ログ、個人用データは同梱しない。開発履歴を含む元のZIPは必要に応じて別途保管する。

### 検証・コミット

- 回帰試験は実際の統合先のコードベースを基準に行う。別の開発ベースでの合格件数を現在の合格件数とみなさない。試験が失敗した場合は原因を調査し、無根拠な許容値緩和・除外・削除を行わない。未実施のネイティブ検証は未実施と記録する。
- v20261130.0からランチャー試験は固定件数ではなく非空・重複なし・必須ノードIDの収集を確認する。
- 既存の `main` ブランチを使用し、ブランチ分け、履歴書き換え、強制pushは行わない。変更目的の異なるコミットは分離し、Conventional Commitsを使用する。今回は `fix(tests): update native OpenVSP test count` と `feat: add geometry visibility analyses` を分ける。push前に差分・未pushコミットを確認する。
- 文書には現行実装と検証範囲を反映する。過去の実測・既知の不合格は履歴として残す。今回のVisibilityと無関係な機能差の解消、文書全体の整合性改善は独立の作業として扱い、配布ZIP全体の上書きによって解消しない。

### v20261128.6統合版で確認された既知の文書差

旧開発ベース由来の記述が本書、README、THEORY、VERIFICATIONに残る。今回の統合で旧機能を追加したわけではない。具体的には `vsp_component_stability`、`VSPAEROComponentStability.py`、`VSPAEROADB.py`、`_inertia.py`、`tools/run_vspaero_verification.py`、`tools/verification_mesh.py`、`tests/_fixtures.py`、`tests/test_cst.py`、`tests/test_vspaero_component_stability.py`、`run_vv_gamma_sweep.ipynb` は統合先に存在しない（関数またはファイル）。これらの旧記述・コマンドは現行版での利用可能性を示さない。現行のVv–Gamma Notebookには `test_vv_gamma_chart.ipynb` があり、`tree.ipynb` も保持する。旧開発ベースのネイティブランチャーのJUnit XML/SKIPPED処理の説明も現行ランチャーの契約ではない。個別の仕様・利用例は実際のコードを優先し、全体的な再整理は別途行う。今回の回帰試験の結果は [VERIFICATION.md](VERIFICATION.md#v202611286-実リポジトリへの統合検証) を参照する。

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

## Visibilityの実装

単一点From PointとLook Atの既存公開関数は共有のケース管理用 context manager を利用する。v20261201.2の追加3関数は本書末尾を参照。`vsp_from_point_visibility(vsp, point, geom_set=None, *, geom_ids=None, verbose=1)` は `(boundaries, summary)`、`vsp_look_at_visibility(vsp, azimuth, elevation, geom_set=None, *, geom_ids=None, verbose=1)` は `(surfaces, subsurfaces, tags, summary)` を返す。角度は度、座標と面積はモデル単位。`verbose=0` は Python stdout と概要出力を抑制するが、ネイティブの stdout が残る場合がある。Look AtのWARNINGはstderrに無条件出力するため、verboseに依存しない。

共有 context manager の責務は、一時 Set・Blank Geom・Geometry Analysis Case・Results・Analysis Manager の CaseID 入力の管理に限定する。`ExecAnalysis("GeometryAnalysis")` は各公開関数で実行し、Results 数と返却 ID を確認してから解析固有の結果を読み出す。元のケース・Results・Set名・個数は維持する。一時 Set は既存ユーザー Set を利用し、所属を復元する。ネイティブクラッシュ、復元API自体の失敗、同一モデルへの並行操作は保護対象外。GUI選択や内部タグキャッシュは復元対象外。

From Point は XYZ_TARGET の `fov_vec` 未初期化を避け、Blank の Set を Secondary に指定する。入力位置が本当に取得できたか Center Results で照合する。空の Primary Mesh は公式APIでは失敗するため、空のSetを解析する特殊実装は追加しない。完全遮蔽で境界が空だが結果が正しく生成されている場合は正常結果。

Look At の Surface、SubSurface、Tag の3表は別の集計粒度であり加算不可。Solar Areaは対象外。タグを自動選択しない。Engine Representation はモデル側で設定する。

### 機能の位置付けと保守方針

From Pointは正式機能。非対称モデルでの6方向の判定と5項目の状態復元を確認済み。ただし極付近の偽可視領域、微小領域・完全遮蔽の判定、連続実行時のメモリなどの制約は残る。Look AtはExperimentalとして保持する。関数冒頭で `print(..., file=sys.stderr, flush=True)` により英語のWARNINGを毎回出す（入力検証・stdout抑制より前、verboseに依存しない）。警告解除引数やバージョン判別による自動解除は設けない。OpenVSP本体の改修、独自計算、角度補正、領域の自動除去は行わない。

v20261128.6では一時診断 `tools/diagnose_visibility.py` と視認性専用試験 `tests/test_visibility.py` を撤去する。モデル生成スクリプトはv20261128.5で撤去済み。既存他機能のテストとランチャー、3つのVSP3、利用例Notebook、過去の検証記録は維持する。将来再検証する場合は開発版v20261128.5のZIP（Look Atの診断はv20261128.4）を参照する。現行版ではこれらの一時スクリプトは利用できない。実測条件・結果は [VERIFICATION.md](VERIFICATION.md) を参照する。

将来のOpenVSPでLook Atを正式機能化する場合はリリースノートと関連C++ソースの差分を確認し、同じサンプルで正面・斜め方向の精度、計算負荷、再現性を確認した上で判断する。バージョンが上がっただけではWARNINGを解除しない。

## v20261128.9 ナセル候補の生成・検証

基準: 利用者のmain `08be2d4`（v20261128.8、全128ファイル照合・Windows 76件合格・Push済みのログ）。開発用ZIPは別ディレクトリに展開し、Git管理の正規リポジトリを変更しない。配布済み.8と全追跡ファイルを照合する。既存3 VSP3・全解析コード・全テストを維持。追加予定モデル1件だけを受入後に収録する。汎用航空機は追加しない。

`python -u tools/diagnose_nacelle.py --report-dir <outside-source-tree> --timeout 300 --fine` をOpenVSP 3.50.5環境で実行する。65/9と129/17は別プロセスで生成し、各VSP3・実測座標NPZ・sections.csv・面積体積・全リング・ログ・画像を保存する。GUI撮影も別プロセス（既存のcapture_vsp3_viewsを利用）。`--skip-gui` はGUI未実施として扱い最終受入しない。失敗やタイムアウトのデータも保管する。正常終了は目視合格を意味しない。正式採用前に両密度の精度/時間と外観を比較し、適切な一候補を選ぶ。生成・診断スクリプトは完成版では撤去する。Gitへの反映は目視・数値検証後に限る。

## v20261128.10 ナセルの正式収録と統合

正規ベースはmain `08be2d4` の .8（128ファイル、SHA-256 `d63be1aaf37bfa28b63b8046dd949e8a1c4a66466c5c815559f87b03fa36267a`）。.9は検証専用でありコミットしない。利用者ログで .8 の全ファイル照合、mainとorigin/mainの一致、cleanを確認した。正式版では診断ZIPのFine候補をそのまま `examples/models/Visibility/Visibility_Nacelle.vsp3` に追加し、`tools/diagnose_nacelle.py` を .9 から撤去する。旧3 VSP3・全src・全testsは .8 と同一。画像・NPZ・CSV・ログ・Coarse候補は収録しない。生成・診断を再現する場合は .9 ZIP と当時の診断ZIPを参照する。現行版では一時スクリプトは実行できない。

利用例Notebookはモデル名の選択でSet・評価点を設定する。既定はStraightDuct、Look Atは任意実行（既定False）のまま。公開API・全方向の生結果・無条件WARNINGは変更しない。統合前に .8 全追跡ファイルと作業ツリーを照合し、変更7ファイルと新規VSP3 1ファイルのみ反映する。mainのまま履歴変更なし。コミット例 `feat(examples): add validated nacelle visibility model`。Git反映およびWindowsでの完成版回帰試験は利用者が実施する。

### v20261130.0 コンポーネント別6分力の制約適正化

基準は利用者添付 `OpenVSP-main_v20261128.11.zip`。Git履歴は含まれずHEADは未確認。公式3.50.5のソルバーC++は変更しない。主な変更: `VSPAEROComponentForces.py`（設定・追加出力・実効CG・診断）、`VSPAEROCpViewCapture.py`（面積診断・構造検証・コメント保持）、`AnalysisVSPAERO.py`（未検証API設定の明示）、各対応テスト、Notebook、README・文書、pyprojectバージョン。Mode・超音速・VSP3地面効果の正式対応は保留。実測と未実施事項はVERIFICATION参照。


### v20261130.2 後流荷重補正の復元

基準は `OpenVSP-main_v20261130.1.zip`。CRM-HS関係を含む既存ファイルは保持。`VSPAEROComponentForces.py` で `_wake_reference_scale()`、`_wake_solver_context()`、`_correct_wake_group_rows()` と既存 `_group_rows()` を使用する。補正判定は同一ケースの全機HistoryとGroup 0の全反復を用いる。確認済みバイナリのSHA256リストを更新するには、該当ソース・バージョン、保存生出力のH0/H1、個別Group補正・回帰結果を確認すること。SHA256不明のソルバーをバージョンだけで許可しない。公開APIへの補正スイッチは導入しない。

`tests/fixtures/wake_correction/` は小規模の合成入力とWindows第二次診断の生出力を収録（来歴は同README）。ネイティブ試験用のバイナリは配布しない。`python -m pytest -q`、`python -m pytest -q -m native_solver tests/test_vspaero_component_forces_native.py -k wake_correction` を実行。VSP3 APIの自由Wake試験は `python -m pytest -q -m native_vspaero tests/test_vspaero_component_forces_native.py`。公式C++の3行修正との比較は正式リポジトリ外の一時的なソース・バイナリで実施し、配布物へ含めない。実施済みと未実施はVERIFICATIONに記載する。

## v20261201.2 多点From Pointの実装

開発ベースは利用者添付 `OpenVSP-main_v20261201.1.zip`（Git履歴なし、HEAD未確認）。`AnalysisVisibility.py` に3公開関数を追加し、既存単一点関数・ケース管理・Look Atは変更しない。`vsp_from_points_visibility` は座標列を順に処理して `Sample_ID` 付き境界表と座標・状態・全Summary・時間・Cached列のサンプル表を返す。面積重みはサンプル表の行順で渡す。`calc_visibility_area_fraction` はOpenVSP不要のNumPy走査線積算、`plot_visibility_area_contour` はpcolormeshと任意等値線を描画し(fig, ax)を返す。角度範囲幅は刻みの整数倍。描画は各軸2セル以上を要求する。

保存先は単一writer専用。manifestはschema・現在のmodel_key・OpenVSP版・Setと対象IDを照合する。点別JSONは一時ファイルから置換し、成功点の座標・リング・Summaryを保持する。失敗点を記録して例外終了し、再開時は再試行する。ネイティブクラッシュ時は直前の成功点まで保持。CSVは全点成功時の集約出力であり再開元ではない。モデルキーは利用者の責任で現在の全解析条件を識別すること。異なる対象IDや座標を拒否するため、再読込でIDが変化した場合も再利用しない。並列化、ケース再利用、自動適応分割は行わない。

テスト: `python -m pytest -q tests/test_visibility.py`（オフライン）。Windowsの隔離ネイティブ試験は `python tools/run_native_pytest.py --marker native_openvsp --list-only` でIDを確認後、例として `python tools/run_native_pytest.py --marker native_openvsp --nodeid "tests/test_visibility.py::test_native_multi_point[StraightDuct-64]" --timeout 3600`。Nacelle-64、Engine-4も別プロセスで実行する。ネイティブ実行時間・収束指標・状態復元を確認し、StraightDuctには暫定理論誤差ゲートを設定。長時間実行時のメモリ安定性は実測後に判断する。OpenVSPがない環境でネイティブ合格とは記録しない。


## CFD Meshの開発・試験

`src/openvsppy/geometry/AnalysisCFDMesh.py` の公開関数はネイティブAPIを親プロセスへimportしない。`sys.executable -u -m openvsppy.geometry.AnalysisCFDMesh --worker request.json` で同じ環境の子プロセスを起動する。失敗時の作業ディレクトリ（出力先の `.STEM-cfdmesh-*`）は削除しない。`native.log`、`request.json`、生成段階に応じて `mesh.stl`、`result.json`、`summary.json` を確認する。正常出力は既存ファイルを上書きしない。`timeout` はネイティブ子プロセスの時間制限であり、Python側のSTL検証時間を含まない。`verbose=2` で捕捉できたログを表示するが、GUIメッセージがすべて標準出力へ送られる保証はない。

```powershell
$env:PYTHONPATH = (Resolve-Path '.\src').Path
python -m pytest tests/test_cfd_mesh.py -q
python -m pytest tests/test_cfd_mesh.py -m native_openvsp --collect-only -q
python tools/run_native_pytest.py --marker native_openvsp --nodeid 'tests/test_cfd_mesh.py::test_native_cfd_mesh_crm_hs' --timeout 4200 --heartbeat 30
```

全機試験の前に球、重複球、相対長、単独翼、ナセル、G103Aの試験を順に実行する。STLの独立検証には既存依存のNumPy、pandas、SciPyを使う。新規依存なし。ネイティブの最大メモリ計測はこの関数では行わない。

## 通常STL・CompGeom STLの開発・試験

`AnalysisSTL.py` のワーカーは入力VSP3のコピーを別プロセスで読み込み、分割数を読み戻して初期枚数を概算し、CompGeom結果と生成MeshGeomのIDを照合する。元のモデルを保存しない。対応Geomは Wing、Fuselage、Stack、Pod、Ellipsoid の通常の正体積曲面に限定する。分割区間数を倍率調整し、`SectTess_U` は0始まりXSec番号1以降に対して指定する。固定UVの簡易不変性確認を実施する。`_surface_mesh.py` はCFD Meshと共用し、旧private importを維持する。既定の入力概算上限25万枚、出力上限50万枚。上限はメモリ使用量の保証ではない。失敗時には `.STEM-stl-*` を保持し、既存出力を上書きしない。

```sh
python -m pytest tests/test_stl.py tests/test_cfd_mesh.py
python -m pytest tests/test_stl.py -m native_openvsp --collect-only
```

ネイティブ試験は個別選択して実行する。CRM-HS全機に対するCFD Mesh試験の再実行はSTL機能の検証に不要である。

### v20261205.2 数値的な境界頂点の座標統一

`_prepare_exported_stl()` はCompGeom出力のみを対象に、完全一致で開放辺を検出した場合に境界頂点の近傍探索を行う。許容距離はBounding Box対角長の1e-12倍。その他の基本トポロジー異常、過密な近傍（16頂点超）、許容距離を超える連鎖的な統合、三角形の退化・向きの反転、完全一致で閉じない候補は拒否する。面積・符号付き体積の変化も検査する。補正時は17桁の有効数字で書き出して再読込し、三角形の順序・Region名・座標を照合する。元のネイティブ出力を `.raw.stl` として保存する。`_analyze_surface_mesh()` の完全一致検査とCFD Meshの呼び出し契約は変更しない。

一時検証プログラムの `--replay-r02` は、保存されたR02のSTL、VSP3、設定、Results、ログおよびTessellation CSVのSHA-256を検査し、新しい実行ディレクトリで同じ出力検証関数を実行する。旧実行を変更しない。ネイティブ時間は過去の計測値として記録する。

### STL生成機能の保守と検証記録

`vsp_export_stl()` の `geom_set` と `geom_names` は排他的である。`tessellation_scale` は分割区間数を調整し、その後 `tessellation_overrides` の絶対値を適用する。`SectTess_U` の辞書キーは整数のXSec番号とする。JSONから設定を読む場合は文字列キーを整数に変換する。`Tess_W` 等のParmの読み戻し値と `GetUWTess01()` の曲面評価点数はそれぞれ記録する。特にWINGでは両者が異なることがある。

正常終了時は `.stl`、`.regions.csv`、`.tessellation.csv`、`.summary.json`、`.stl.log` を生成し、数値的な補正を行った場合は `.raw.stl` も保持する。`Basic_Validation_Passed` は基本検査の結果である。CompGeomとの面積・体積の相対差0.01%超は警告として扱う。複数solid出力の制約は[理論](THEORY.md#compgeomによるstl出力)を参照。

2026年12月5日のCRM-HS検証では、保存済み分割設定と2種類の局所細分化を比較した。実行条件、測定値と検証資料の識別情報は[モデル固有のSTL検証記録](../examples/models/CRM-HS/validation/stl/README.md)に収録する。局所細分化条件はCRM-HSの利用例として管理し、汎用関数の既定値は維持する。文書整理版 `v20261205.3` のPython実装・パッケージバージョンは `v20261205.2` と同一である。
