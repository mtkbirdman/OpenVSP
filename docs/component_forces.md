# コンポーネント別6分力・ADB集約 実装ノート

対象: OpenVSP / VSPAERO 3.50.5、OpenVSP-main v20261126.0。C++改修なし。

## 仕様

`VSPAEROComponentForces.py` の `vsp_component_sweep()` は元VSP3をコピーし、既存 `vsp_sweep()` の内部準備モードで公式APIの `StopBeforeRun` を指定する。共通 `.vspgeom` と `.vkey` を1回生成して使用する。`run_component_sweep()` は準備済みファイルから独立して実行でき、OpenVSP APIなしで使用可能。どちらも `(polar, group_polar)` を返す。既存 `vsp_sweep()` の通常動作は変更しない。

`.vkey` の実使用Partを `.vspgeom` の第1メッシュレベルのUVデータで絞り、`geomcopy#` をGeom IDごとに集約する。ソルバーの外部Component IDから内部IDへの変換配列の範囲を検証する。グループ名は `G001` 等。固定グループの慣性行列逆行列演算が特異にならないようダミーの正の質量と主慣性モーメントを与える。固定翼解析では運動を与えない。

飛行条件はReynolds・Beta・Mach・AoAの順の直積。CLIは1ケースずつ実行し、通常の `.polar` を同一ヘッダーで集約する。39係数についてGroup 0と全機Polarの一致、30の力係数と移送済み非粘性モーメントのグループ総和を検証する。`.history` の最終反復と一致することも検査。暫定の加算許容誤差は `atol=1e-6, rtol=1e-5`。残差がソルバーの非線形収束条件を満たさない場合は警告し、Group Polarヘッダーにも記録する（解析の精度を保証しない）。

## 係数と基準点

Group Polarは標準Polarと同じ条件名・係数名・係数順を使用する。例外は原点基準のモーメントに付ける `_O` 接尾辞、CG基準へ移送した非粘性 `CMix CMiy CMiz`。1行は1飛行条件・1Geom。全47列。コメントにJSON形式のメタデータを埋め込み、別ファイルは作らない。原点基準のモーメントを標準PolarのCG基準値と混同しない。

非粘性モーメントは `M_G = M_O - r_G × F_i` を用い、x/z成分をBref、y成分をCrefで無次元化する。非揚力面粘性モデルでは粘性抗力の対応するモーメント加算がないため、一般のCG基準の粘性・合計モーメントは出力しない。CGが原点の場合に限り全成分の総和も厳密に検証する。全機の合計6分力は標準 `.polar` から取得する。

## 生成物とADB

通常のSweepの主要な生成物を同名・同形式で保存し、Geom別係数は `.group.polar` 一つにまとめる。標準ソルバーが出力する `.group.0/.group.1` を含め、個別グループ係数ファイルは最終保存しない（空力係数ファイルを二つに限定する設計）。

ADBはVersion 3の共通ヘッダーとケースごとのGeometry/Solutionを解析し、意味的に共通なヘッダーだけを許可する。Surface名のNUL以降の未使用バイトは比較しない。元のケースバイナリを再エンコードせずコピーする。各ケースの条件を `.adb.cases` と照合する。Reynolds追加条件は標準Sweepと同じ規模にするためADB・History・LODには保存しない。集約された `.vspaero` は元の全条件リストであり、実際に独立CLIで計算したことはGroup Polarに記録する。HistoryのSolver Case番号は集約順に再付番する。ケース別の `.groups` や `.group.N` は消去する。

既存ADBパーサーを再利用する。実際の3.50.5ソルバーの混在G103A fixtureで、14,140三角形中2個のキャッシュ面積と頂点からの計算面積に約6～9%の差があったため、面積検証は少数かつ差15%以内の例外を許容する。広範または大きな不一致、節点範囲、非有限値、途中切断、余剰バイトなどは引き続き拒否する。原因の厳密な確定はしていない。形状座標、圧力、渦強度の変更は行わない。

保存先を未作成のディレクトリに限定し、全ケースの検証後に一時ディレクトリから成果物を移動する。失敗時には一時ディレクトリを残す。`keep_intermediate_files=True` は明示的なデバッグ用。独自の保存モードや独立したCSV・JSONは導入しない。

## ソース根拠

- `src/vsp_aero/Solver/VSP_Geom.C`: `ReadGroupFile()`, VSPGEOM v3/`.vkey`読込、外部Component IDから内部IDへの変換。
- `ComponentGroup.C`: `LoadData()`、固定グループのOVecの原点へのリセット。
- `VSP_Solver.C`: 非粘性・粘性積分、Group 0のXYZcg、`OutputForcesAndMomentsForGroup()`, `WriteCaseHeader()`, `WriteOutAerothermalDatabaseHeader/Geometry/Solution()`。
- `vspaero.C`: `Solve()`、Reynolds数の荷重再計算、標準Polarの順序。
- `VSPAEROMgr.cpp`、`AnalysisMgr.cpp`: 入力生成・`StopBeforeRun`、CLIコマンド。

## 試験方法

```
python -m pytest -q
# 環境変数 VSPAERO_BINARY に公式3.50.5の実行ファイルを設定
python -m pytest -q -m native_solver tests/test_vspaero_component_forces_native.py
# 公式OpenVSP Python APIを導入した環境で
python -m pytest -q -m native_vspaero tests/test_vspaero_component_forces_native.py
```

通常のSweepと比較して独立CLIは遅く、初期解の継承とReynolds荷重再計算の再利用をしない。そのため全機の各係数が通常の複数条件Sweepとビット一致することは保証しない。比較は同条件の単点実行で行う。純VLM・純Panel、Windows公式バイナリ、API入力生成、公式Viewerでの表示および実機との精度比較は別途検証が必要。

## v20261126.0 検証実績

- 添付の公式3.50.5ソースからソルバー単体を無改修でLinux上にビルド。配布ZIPにビルド済みバイナリは含めない。
- G103A由来の混在モデルの単点CLI試験で全機39係数、グループ力総和、非粘性モーメント移送の一致を確認。
- ネイティブ複数条件試験（AoA 2/4 deg、Beta 1 deg、Re 2.12/3.0百万）は合格。全機4行、4グループ16行、代表ReのADB 2ケース。通常の非グループ単点CLIと係数・Cpが一致した。
- fixtureはWake反復1回であり全4ケースで非線形収束基準を満たさない旨の警告が出た。これは機能検証であり収束解の精度検証ではない。
- 舵面の追加試行では既存fixtureにネイティブ `.ControlSurfaces.taglist` と `.tag` が存在しないため公式ソルバーが拒否した。実装はこれらを `.csf` とともに保持するよう修正し、必須入力不足を早期拒否する。ただし、実際の舵面偏向の動作は未検証。舵面付きモデルは公式APIで必要なタグを生成し、追加V&Vを行うこと。
- OpenVSP Python API本体が環境にないためVSP3からのAPI統合試験・Notebook実行は未実施。追加したネイティブAPI試験をユーザー環境で実施すること。
