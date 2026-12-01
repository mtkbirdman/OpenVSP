# コンポーネント別6分力・ADB集約 実装ノート

対象: OpenVSP 3.50.5 / VSPAERO 7.2.2。コンポーネント解析実装 v20261130.2（基準ZIP v20261130.1）、文書更新 v20261130.4。公式C++・配布バイナリは無改修。

## 仕様

`VSPAEROComponentForces.py` の `vsp_component_sweep()` は元VSP3をコピーし、既存 `vsp_sweep()` の内部準備モードで公式APIの `StopBeforeRun` を指定する。共通 `.vspgeom` と `.vkey` を1回生成して使用する。`run_component_sweep()` は準備済みファイルから独立して実行でき、OpenVSP APIなしで使用可能。どちらも `(polar, group_polar)` を返す。既存 `vsp_sweep()` の通常動作は変更しない。

`.vkey` の実使用Partを `.vspgeom` の第1メッシュレベルのUVデータで絞り、`geomcopy#` をGeom IDごとに集約する。ソルバーの外部Component IDから内部IDへの変換配列の範囲を検証する。グループ名は `G001` 等。固定グループの慣性行列逆行列演算が特異にならないようダミーの正の質量と主慣性モーメントを与える。固定翼解析では運動を与えない。

飛行条件はReynolds・Beta・Mach・AoAの順の直積。CLIは1ケースずつ実行し、通常の `.polar` を同一ヘッダーで集約する。39係数についてGroup 0と全機Polarの一致、30の力係数と移送済み非粘性モーメントのグループ総和を検証する。`.history` の最終反復と一致することも検査。暫定の加算許容誤差は `atol=1e-6, rtol=1e-5`。残差がソルバーの非線形収束条件を満たさない場合は警告し、Group Polarヘッダーにも記録する（解析の精度を保証しない）。

## 後流荷重の既知不具合に対する補正（v20261130.2）

OpenVSP 3.50.5 / VSPAERO 7.2.2 の定常 `IntegrateForcesAndMoments()` は Group の `CFiwx/CFiwy/CFiwz` を反復ごとに初期化していない。無次元化済みの前反復値が次の積分に残る。ネイティブ Group 履歴と同じ実行の全機 History を照合し、確認済みバイナリで混入を識別した場合のみ `G_final - G_previous / K` を各 Group に独立適用する。`K=0.5*Sref*Vref**2`（密度なし）。Vref は明示値、なければ Vinf、両方省略なら100。Vref 明示時は Mref が必要。実効値をソルバーログでも照合する。

補正対象は後流非粘性力3成分と、風軸・後流合計の9係数だけ。表面荷重、粘性荷重、モーメント、Polar、History、ADB、追加出力は変更しない。Group全履歴の反復番号・恒等式、Historyとの対応、補正後の39係数、力の総和・モーメント移送を検証する。最終荷重比較の `atol=1e-6, rtol=1e-5` は維持する。初期化漏れ識別には別の出力丸め精度ベースの判定を用いる。

通常の出力と判定した場合・単反復・全Groupの混入が出力分解能以下の場合は無補正。Group 0で相殺される場合も個別Groupを確認する。未確認SHA256で識別可能な混入、または相殺等で判定不能かつ有意な混入可能性があれば拒否する。確認済みSHA256は `WAKE_CARRYOVER_SOLVERS` を参照（Windows公式配布1種および今回のLinux検証ビルド1種。バージョン文字列だけで許可しない）。同じソースからの再ビルドでもSHA256が変わり得るため、未確認バイナリの補正利用には別途回帰検証と登録が必要。復元時の丸め・桁落ち誤差が許容範囲を超える場合も拒否する。任意のKでの復元は保証しない。

`group.attrs['WakeForceCorrection']` に Method/MethodVersion、SolverVersion/SHA256、実効基準量、CorrectedCaseIDs、ケース別 Status/H0/H1・反復番号・Group 0後流力3成分の最大差、補正を行ったGroupの生最終値・生直前値・除去量・推定誤差上限を保存する。47列、FormatVersion=1、公開APIは維持。旧Group Polarを読み込む際に自動補正しない。生Group出力が必要なら `keep_intermediate_files=True`。失敗時は従来どおりscratchを残す。

## 公式ソルバーの既知の制約

### 前縁Edge探索失敗・未初期化変数

OpenVSP 3.50.5 / VSPAERO 7.2.2の `VORTEX_TRAIL::init()` およびコピー代入には `LE_Edge_` の初期化・引継ぎがない。`VSP_GEOM::StoreWakeKuttaEdges()` は前縁候補の探索失敗を検査せず、`UpdateMeshes()` と `IntegrateForcesAndMoments()` ではそのIDを境界検査なしに使用する。候補が存在しないメッシュでは、誤ったEdge参照により局所翼弦、ストリップ面積、局所流速、Reynolds数、粘性力・モーメントが変わり得る。同じ入力でも粘性荷重が変動する場合がある。

第二次Windows診断のG103A由来Mixedメッシュでは、256ストリップ中1区間（垂直尾翼根元）に変動が集中した。保存メッシュの前縁探索条件とLODの異常翼弦長・流速を照合した結果、この欠陥が原因であることを強く支持する証拠を得た。ただし、該当変数の実行時観測やC++修正版による介入試験は行っていない。第一次診断でのアクセス違反（0xC0000005）も不正なEdge参照で説明できる可能性があるが、クラッシュ時のスタック・変数値がないため因果関係は未確定。第二次診断と最終統合検証で再発しなかったことは解決を意味しない。詳細なソース箇所・実測値は [VERIFICATION.md](VERIFICATION.md#vspaero-722の前縁edge探索不具合) を参照。

### 粘性荷重の取り扱い

正しい前縁位置・局所流速をネイティブ出力だけから一意に復元できないため、後流荷重の既知の反復混入補正とは区別し、粘性荷重は補正しない。平均化、特定ストリップの除外、形状依存の異常検出、許容誤差緩和、合格するまでの再実行・結果選別は行わない。ソルバーが正常終了し、既存の構造・荷重整合性検証を満たした場合には従来どおり成果物を保存する。異常終了・検証失敗時は正式成果物を公開せず、従来どおりscratchを保持する。

同じ誤った粘性力が全機とGroupに積分された場合、同一実行内の荷重総和検証だけでは検出できない。正常終了や係数の整合性・再現性は、前縁探索の正当性、粘性荷重の物理的妥当性、収束性を保証しない。前縁Edgeの欠陥と粘性荷重非再現性は公式ソルバーの既知の制約として受容する（修正済みではない）。

### 利用上の注意

観測した全機抗力係数の実行間差は真値に対する誤差上限ではない。同じ誤ったEdgeを毎回参照する可能性があり、他形状・メッシュでの発生頻度・影響範囲も不明である。概念設計・予備設計では制約を認識したうえで利用し、粘性荷重、微小な抗力差、最適化を重視する場合は必要に応じメッシュ確認・独立手法との比較・実行間再現性評価を行う。非粘性荷重についても通常のメッシュ・収束性・物理モデルの評価を省略しない。準備済み入力の地面効果は実験的対応のままとする。実機安全性・耐空性を本ツールの結果だけで保証しない。

## 係数と基準点

Group Polarは標準Polarと同じ条件名・係数名・係数順を使用する。例外は原点基準のモーメントに付ける `_O` 接尾辞、CG基準へ移送した非粘性 `CMix CMiy CMiz`。1行は1飛行条件・1Geom。全47列。コメントにJSON形式のメタデータを埋め込み、別ファイルは作らない。原点基準のモーメントを標準PolarのCG基準値と混同しない。

非粘性モーメントは `M_G = M_O - r_G × F_i` を用い、x/z成分をBref、y成分をCrefで無次元化する。非揚力面粘性モデルでは粘性抗力の対応するモーメント加算がないため、一般のCG基準の粘性・合計モーメントは出力しない。CGが原点の場合に限り全成分の総和も厳密に検証する。全機の合計6分力は標準 `.polar` から取得する。

## 生成物とADB

通常のSweepの主要な生成物を同名・同形式で保存し、Geom別係数は `.group.polar` 一つにまとめる。標準ソルバーが出力する `.group.0/.group.1` を含め、個別グループ係数ファイルは最終保存しない（空力係数ファイルを二つに限定する設計）。

ADBはVersion 3の共通ヘッダーとケースごとのGeometry/Solutionを解析し、意味的に共通なヘッダーだけを許可する。Surface名のNUL以降の未使用バイトは比較しない。元のケースバイナリを再エンコードせずコピーする。各ケースの条件を `.adb.cases` と照合する。Reynolds追加条件は標準Sweepと同じ規模にするためADB・History・LODには保存しない。集約された `.vspaero` は元の全条件リストであり、実際に独立CLIで計算したことはGroup Polarに記録する。HistoryのSolver Case番号は集約順に再付番する。ケース別の `.groups` や `.group.N` は消去する。

既存ADBパーサーを再利用する。公式 `WriteOutAerothermalDatabaseGeometry()` はキャッシュ面積とfloat32節点座標を別々に書く。従来の0.5%診断閾値を維持するが、G103A由来の15%・0.1%個数の拒否閾値を廃止する。面積差は警告（個数・最大相対差）であり、ファイル破損の証明ではない。非有限値、負面積、節点範囲、ヘッダーに存在する正Surface IDとComponent IDの不一致、途中切断・余剰バイトは拒否する。座標・圧力・保存面積を変更しない。幾何的な妥当性や面積の真値は保証しない。

保存先を未作成のディレクトリに限定し、全ケースの検証後に一時ディレクトリから成果物を移動する。失敗時には一時ディレクトリを残す。`keep_intermediate_files=True` は明示的なデバッグ用。独自の保存モードや独立したCSV・JSONは導入しない。

## 付加出力（v20261130.0）

| 入力 | 出力 | 保存規則 |
|---|---|---|
| `NumberOfQuadTrees` | `.quad.cases`, `.case.N.quad.M.dat` | 最初のReはルート（ADBのケース番号）、その他はケース別（ネイティブ番号1） |
| `NumberofSurveyPoints` | `.svy` | 最初のReはヘッダー1個・ケースブロック連結、その他はケース別 |
| `Write2DFEMFile=1` | `.fem2d` | 全条件ケース別、元データのまま |
| `WriteTecplotFile=1` | `.tec.dat` | 全条件ケース別、元データのまま |

例（準備済み `.vspaero` 内の該当設定を置換・追加する。重複定義は禁止）：

```text
NumberofSurveyPoints = 2
1 2.0 0.0 2.0
2 3.0 1.0 2.0
QuadTreeBufferLevels = 0
NumberOfQuadTrees = 1
1 2 0.25
Write2DFEMFile = 1
WriteTecplotFile = 1
```

ケース別ディレクトリは `case_outputs/case_000001/` 等。`group.attrs['CaseOutputs']` の `CaseID`、`ADBCaseID`（代表Re以外はnull）、`Files` と条件で対応付ける。追加出力が無ければ従来構成を維持する。全出力の存在、書式、レコード数・接続・有限性を検証してから公開する。SurveyのY/Zは公式書式 `%10.5f%10.5f` で隣接する場合も処理する。出力の物理的精度・Viewerでの表示検証は別途必要。公式APIはSurvey Pointsを0として生成するため、Surveyは準備済み入力で指定する。

## 地面効果（準備済み入力CLIのみ・限定検証済みの実験的対応）

`run_component_sweep(..., ground_height=H)` は正の有限なCG地上高H（モデル長さ単位）を指定する。`-groundheight` を公式CLIに渡し、回転・移動はソルバー自身が行う。指定AoAと内部AoA=0を分離する。全機・Group Polarの条件列は指定AoA、力・モーメントはネイティブ座標系。モーメント移送には実効CG `(X_cg,Y_cg,H)` を使用する。元Polarは全ケース個別保存。History/LOD/ADBはネイティブ内部AoAを維持し、ADBケースコメントも保持する。メタデータの `GroundEffect` および `CaseOutputs` を確認する。ヘッダーが一致しないADBを無理に連結しない。地上高一定、機体固定軸への逆変換なし。VSP3経由の自動設定引継ぎとModeはAPI実機検証ができないため従来どおり拒否する。

## 維持する制約

正の亜音速Mach（0 < M < 1）、Symmetry=0、Inlet/Nozzle/Rotor=0、安定微係数・非定常OFF、固定プロペラ、既存.groupsなし、VSPGEOM/ADB v3、API Wake反復3～255。Geomの対称コピー自体は禁止しない。Mach=0の内部補正、音速・超音速、Mode、VSP3地面効果は正式対応を保留する。既定係数比較許容誤差は変更しない。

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

通常のSweepと比較して独立CLIは遅く、初期解の継承とReynolds荷重再計算の再利用をしない。そのため全機の各係数が通常の複数条件Sweepとビット一致することは保証しない。比較は同条件の単点実行で行う。検証範囲は [VERIFICATION.md](VERIFICATION.md) を参照。v20261130.2のWindows最終統合検証はオフライン141/141、ネイティブCLI10/12（新規後流補正8/8）、G103A VSP3統合3/3。純VLM・非対称VLMの自由WakeとG103A自由WakeのQuadTree OFF/ONは合格した。既存Mixed・地面効果の独立実行間の粘性荷重比較2件は不合格のまま保持する。公式Viewer、Notebook全セル実行、実験・実機との物理精度比較は未実施。v20261130.4では文書のみを更新し、解析・試験コード・fixture・数値許容誤差を変更せず、新規ネイティブ試験は行わない。

## v20261126.0 検証実績

- 添付の公式3.50.5ソースからソルバー単体を無改修でLinux上にビルド。配布ZIPにビルド済みバイナリは含めない。
- G103A由来の混在モデルの単点CLI試験で全機39係数、グループ力総和、非粘性モーメント移送の一致を確認。
- ネイティブ複数条件試験（AoA 2/4 deg、Beta 1 deg、Re 2.12/3.0百万）は合格。全機4行、4グループ16行、代表ReのADB 2ケース。通常の非グループ単点CLIと係数・Cpが一致した。
- fixtureはWake反復1回であり全4ケースで非線形収束基準を満たさない旨の警告が出た。これは機能検証であり収束解の精度検証ではない。
- 舵面の追加試行では既存fixtureにネイティブ `.ControlSurfaces.taglist` と `.tag` が存在しないため公式ソルバーが拒否した。実装はこれらを `.csf` とともに保持するよう修正し、必須入力不足を早期拒否する。ただし、実際の舵面偏向の動作は未検証。舵面付きモデルは公式APIで必要なタグを生成し、追加V&Vを行うこと。
- OpenVSP Python API本体が環境にないためVSP3からのAPI統合試験・Notebook実行は未実施。追加したネイティブAPI試験をユーザー環境で実施すること。
