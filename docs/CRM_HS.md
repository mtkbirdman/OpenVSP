# NASA High-Speed CRM — 全機モデル生成・実装仕様

対象ベース: OpenVSP-main v20261201 / OpenVSP 3.50.5。v20261201.1 は6 Geomの局所形状修正版。本書は実装のベースラインであり、完成・検証済みモデルを宣言するものではない。

## 1. 目的・対象

NASA High-Speed CRM の公称1G巡航形状、WBNPH、iH=0°、実機スケール、m単位、NASA原点（X後方、Y右舷、Z上方）を、ネイティブのWING/FUSELAGE/STACK/BORで再構築する。垂直尾翼、ファン面、降着装置、翼端装置は追加しない。左右対称、基本胴体と翼胴フェアリングを分離した6 Geom。公式CADの露出OMLとナセル内面を最優先し、内部補完形状・CAD修復は明示する。形状忠実度、編集性、解析適合性を別々に評価する。

既存CRM-HSは近似モデル。XML上のVehicle名はB777-9x、FuselageGeom/WingGeom/WingBodyFairing/HTailGeom/VTailGeomの5 Geom。ナセル・パイロンなし。保存済み .vspaero の Sref=415.50831178037123、Cref=8.3533481148123858、Bref=59.275654533451188、Mach=0.6、Re=1e7。旧モデルを正解として用いない。既存のBoeing_777-9x_modは別モデルであり変更しない。

## 2. ディレクトリの責務と目標構成

```text
OpenVSP-main/
├── README.md
├── docs/
│   ├── CRM_HS.md                   # 本書：CRM固有の仕様・実行手順・近似方針
│   ├── DEVELOPMENT.md              # 既存の開発・環境・テスト方針
│   ├── THEORY.md                   # 既存の汎用理論
│   └── VERIFICATION.md             # 検証実績と証拠へのリンク
├── src/openvsppy/                  # 既存の汎用API、CRM専用ロジックを置かない
├── examples/
│   ├── models/
│   │   ├── CRM-HS/                 # 完成時の正式モデル
│   │   │   ├── README.md           # 利用法・出典・検証状況
│   │   │   ├── CRM-HS.vsp3          # 正式版（合格後のみ公開）
│   │   │   ├── data/
│   │   │   │   ├── manifest.json   # 原典のURL、ハッシュ、単位、版、抽出設定
│   │   │   │   ├── aircraft.json   # 基準量、モデル構成、許容値
│   │   │   │   ├── wing.json       # 断面と点列
│   │   │   │   ├── fuselage.json
│   │   │   │   ├── horizontal_tail.json
│   │   │   │   ├── nacelle.json
│   │   │   │   └── pylon.json
│   │   │   ├── validation/         # 正式な集計・比較図・判定
│   │   │   └── view/               # 正式モデルの画像
│   │   └── CRM-HS-legacy/          # 切替時に旧CRM-HSを一式移動
│   └── notebooks/
│       └── crm_hs/                 # 利用例（形状生成処理は重複実装しない）
├── tools/
│   ├── run_native_pytest.py         # 既存
│   └── crm_hs/
│       ├── extract_geometry.py     # OCP：公式CAD → データ
│       ├── build_model.py          # OpenVSP：データ → VSP3 + 実測データ
│       └── validate_geometry.py    # OCP/NumPy：公式CADとの照合
├── tests/
│   ├── test_crm_hs_data.py          # データと数学のオフライン試験
│   └── test_crm_hs_native.py        # ネイティブAPIによる再生成・検証
└── results/crm_hs/                 # Git対象外：作業用CAD、候補、メッシュ、ログ
```

上記は**完成時の目標構成**。今回の実装スナップショットでは旧ファイルを移動・上書きしない。公開切替は全機受入後の一括変更とする。旧 .vspaero/.polar/画像を新モデルへコピーしない。`CRM-HS-legacy/CRM-HS.vsp3`等、旧ベース名は保持する。内部参照は今回検索した .py/.ipynb/.md/.toml/.ps1 には見つからなかったが、リポジトリ外の利用者は移行が必要になる。新CRM-HSの従来パスは同じでも内容・Geom名・ID・座標・空力基準が変わるため破壊的変更と扱う。

CAD/論文は大容量かつ再配布条件未確認のため、Git管理に含めず、利用者指定の外部ディレクトリまたは `results/crm_hs/reference/` に置く。抽出データ・モデル・比較図の公開も利用条件を確認してから行う。別個のpyproject、srcパッケージ、README/DEVELOPMENT/THEORY/VERIFICATIONの複製、独自のテストランナーは作らない。

## 3. 入力・基準値

- 原設計: Vassberg et al., AIAA 2008-6919, Table 1/2、p.7水平尾翼。
- CAD問題: Taylor et al., AIAA 2016-3486（主対象はv03でありv04にそのまま適用しない）。
- NASA配布: https://www.nasa.gov/common_research_model/high-speed-crm/geometry/ 。
- STEPを抽出第一候補、IGESを相互検証に使用。追加のOriginal CAD Filesは翼根補完用に探索し、形状・スケール・版を確認する。

基準ファイル（添付原本から今回計算したSHA256）:

| ファイル | SHA256 |
|---|---|
| CRM03_DPW4_wbt_ih+0_n+p_v04.stp | e9fa944f0161587088d025a90d28b346467a44c667176e53ceee58e1c260ab3d |
| CRM02_DPW4_wbt_ih0_np_v04_rev_barrel.igs | cd99b1184429d2002858cd2d9d98380d475824470ab9ebab88daf2480441f27b |

基準量: Sref=383.6895552 m²、Bref=58.7629 m、Cref=7.00532 m、Mach=0.85、CL=0.50、Re=4e7。全機標準モーメント基準点は (33.67786, 0, 4.51993) m とし、原論文のYref=11.90625 mも別フィールドで保存する。物理的CGと同一とは主張しない。公称翼幅と外接最大翼幅を分ける。以下は前回のCAD調査による暫定参照値であり、抽出工程で再計算する: 全長64.36239 m、最大翼幅58.92031 m、全高8.78147 m、胴体円筒径6.1976 m、水平尾翼最大翼幅21.44397 m。旧VSP3の保存値から流用しない。前回の曲面積単純合計は測定条件による差が未解決のため正式濡れ面積として使用しない。

## 4. 実装方法

### extract_geometry.py

OCP環境で実行。公式CADを読み、ハッシュ・単位・Face数・外接範囲・CADカーネル版を記録。Faceの分類は固定ファイルの初期マッピングと幾何学的署名（位置・面積・曲面種別等）を照合する。番号だけに依存しない。トリム済み面と基底面を区別し、外部露出、流路、内部補完、未判定を明示する。Sewing等は原本を変更せず別作業データとして記録する。

mainの順序: 読込 → 分類 → 主翼 → 水平尾翼 → 胴体 → ナセル → パイロン → JSON保存。共通化するのは平面切断、曲線の点列化、正規化など複数部品に共通する実処理のみ。自動任意航空機分類は作らない。断面の単位変換は読み込み境界で一度だけ行う。

### build_model.py

OpenVSP 3.50.5環境で別プロセス実行。データ読込 → バージョン確認 → ClearVSPModel → 主翼 → 水平尾翼 → 胴体 → ナセル → パイロン → Setと基準量 → 保存 → 再読込 → 実測点列・メッシュ・結果保存。部品単位の生成関数は独立した責務として許容し、主翼と水平尾翼の共通WING生成を一本化する。`--component wing`等は単体試作。v20261130.3以降の`--component all`は`--parts`で指定した独立生成済み5部品を統合する。通常は`run_pipeline.py`を使用する。正式版とは別の候補出力を用い、保存済みモデルからの増分編集は行わない。

既存 `core.util.import_openvsp()`、`find_vspaero_settings_container()`、`find_container_parm()` 等は適所で使用する。既知の3.50.5固有Parm名には直接APIを使い、別の薄いsetterを増やさない。既存 `set_wing_section_driver_for_scaling()` は例外を抑制するため厳密な初期生成では直接 `SetDriverGroup()` と読み戻しを使用する。ネイティブ処理はバージョン確認・必要なParmの存在確認・設定値の読み戻し・形状点の実測を実施する。全点で同一の型変換や検証を繰り返さない。

### validate_geometry.py

CAD環境で実行。生成側の再読込済みVSP3から得た独立サンプル・部品ID・メッシュを受け取り、公式CADとの双方向距離を評価。OpenVSPの `ProjPnt01()` を使う評価はbuild側の実測処理に置き、逆方向はOCPで評価する。離散メッシュを使用する場合は三角形への最近接距離、メッシュ収束・誤差予算を明示（最近接頂点距離を真の曲面距離と混同しない）。比較対象を対応部品・露出状態で限定し、別部品や内部補完面への誤投影を防ぐ。独立評価点は生成点と分離。RMS、P50/P95/P99、サンプル最大、領域別誤差と比較図を出す。GUIの画像だけで合格にしない。

### データ契約

JSONは部品ごとに1ファイルを原則とし、各断面に station_m、LE/TE（翼の場合）、chord_m、twist_deg、断面の局所座標系、点列、後縁端点、source_face_signature、provenance（cad / literature / reconstructed）、exposure（exposed / flowpath / internal / unknown）を記録。胴体等は固有断面位置・中心・幅・高さ・方向・閉曲線点列を記録。翼型は翼弦基準の無次元点列。機体座標点と正規化点を混同しない。許容値と共通座標系はaircraft.jsonに一元化し、manifestに入力ハッシュ・処理版・CADカーネル版・補完理由を記録する。大規模点群は作業ディレクトリに保存し、必要に応じてNPZを使う。CSV/JSON/DATの三重管理は行わない。検証結果はJSONと必要なCSV、図のみ。

## 5. 部品別仕様

| 部品 | 初期方式 | 重要な実装・検証事項 |
|---|---|---|
| 主翼 | WING + XS_FILE_AIRFOIL | 21設計断面（0,.10,.15,.20,.25,.30,.35,.37,.40,.45,.50,.55,.60,.65,.70,.75,.80,.85,.90,.95,1）、必要な追加断面、Y一定切断、前縁はCAD境界、上下後縁中点、有限後縁厚、翼端キャップ、翼根補完 |
| 水平尾翼 | 共通WING生成 | iH=0は絶対角0ではない。根約-2°、端約+1°（前回調査値）。2断面と6断面を比較、CAD基底面から抽出、シール露出を確認 |
| 胴体 | FUSELAGE | 13代表断面、円筒はCIRCLE、他はGENERAL_FUSEを優先し局所のみFILE_FUSE。Angle/Slew/Strength/CurvatureとEq/Symで制御 |
| ナセル | BORの可否評価 → STACK_LOOP | 単一回転軸を全内外断面から推定し残差評価。リップ、流路、出口、断面面積、最小面積。パイロン接続部を補完、貫通を解析形状でも確認 |
| パイロン | WING → 必要時STACK | 5 CAD切断面＋1補完断面。非対称翼型、局所座標を機体座標へ回転。極座標補完廃止、接合線・余分な露出は要検証 |

翼断面はCAD定義LEを原点、TE中点方向を翼弦軸、上面方向を断面法線として正規化する。実翼弦長はLE-TEの距離、角度は符号を明示。Span=sqrt(dY²+dZ²)、Dihedral=atan2(dZ,dY)、LE Sweep=atan2(dX,Span)を初期値とするが、VSP曲面座標で校正する。相対捩り・相対上反角OFF、上反角に合わせた断面回転OFF、XZ内捩りON、LE回転中心・Sweep位置0を試す。翼根断面をジオメトリ回転で表現する必要がある場合も二重回転を検出する。Capは標準→調整→追加断面の順。先に主翼単体で確立する。

胴体断面はY=0鏡像を組み合わせて全周を構成し、胴体自身の対称コピーは作らない。翼・尾翼・ナセル・パイロンの左右対称はXZ面を基準とする。ナセルの局所軸は鏡像後にも確認する。各部品は初期段階で絶対配置し、不要な親子依存は作らない。フェアリング・シールが独立Geomになる場合は論理部品へのマッピングを保持する。

補完優先順位: NASA Original CAD → 関連公開uCRM-9翼型（形状・正規化の整合を検証）→ 近傍外挿 → 諸元に適合する近似。内部補完が外部露出しないことを検証。外部OMLが欠落している場合は推定を公式形状と同一視しない。

## 6. 既存機能の利用・依存関係

- `geometry.AnalysisCompGeom.vsp_comp_geom(vsp, geom_set=..., geom_ids=...)`: 既存CompGeom結果を利用。Wet_Volの配分値は個別厳密体積ではない。独立ソリッドを公式CADが提供していないため体積は当初参考値。
- `visualization.OpenVSPViewCapture.capture_vsp3_views(...)`: GUI撮影は既存関数を使用。現行シグネチャでは複数投影の共通縮尺を保証する引数がない。縮尺を数値検証に使う場合は別途校正済み正投影比較を行う。GUI未実行はMANUAL_REQUIRED。
- `vspaero.VSPAEROComponentForces.vsp_component_sweep(...)`: 合格候補モデルを入力として全機/Group出力を検証。現在ロード中のモデルを置き換えるので別プロセス。出力ディレクトリは未作成のものを指定。Mach>=1非対応、遷音速の妥当性は未確立。初期smokeとMach0.85の試験は分離する。
- `read_vspaero_component_map()` 等で実際のGroup IDを取得。Geom数や左右対称コピーからGroup数を決めつけない。粘性・合計CG基準モーメントなど既存機能の未対応は新規実装の合格条件としない。
- `tools/run_native_pytest.py` と既存pytestマーカーを使用。CAD抽出の実ファイル統合試験は別途明示実行、標準オフライン試験はOCP/CAD/GUIを要求しない。

既存汎用関数の改名・統合は今回行わない。CRM固有の関数をcore.utilに追加しない。汎用化は他のモデルでも同じ責務が実際に必要になった時点で行う。

## 7. 実行インターフェース（v20261201.1）

Windows PowerShell、既存の `crm-cad` と `vsppytools.3.50.5` を使用する。作業ディレクトリはリポジトリのルート。旧 schema 1/2 データは使用しない。収録の schema 3 データを使用するか、公式CADから新規抽出する。旧版PowerShell更新用スクリプトはハッシュとファイル一覧が異なるため再利用しない。

```powershell
$repo = Join-Path $HOME 'OneDrive\Documents\OpenVSP'
Set-Location -LiteralPath $repo
$step = Join-Path $HOME 'Downloads\CRM03_DPW4_wbt_ih+0_n+p_v04.stp'
$iges = Join-Path $HOME 'Downloads\CRM02_DPW4_wbt_ih0_np_v04_rev_barrel.igs'
$data = Join-Path $repo 'examples\models\CRM-HS\data'
# CADの再抽出が必要な場合だけ、新しい出力ディレクトリを指定して実行する。
# conda run --no-capture-output -n crm-cad python -u tools/crm_hs/extract_geometry.py --step $step --iges $iges --output results/crm_hs/data_new
$conda = Join-Path $HOME 'miniconda3\Scripts\conda.exe'
$cadPython = Join-Path $HOME 'miniconda3\envs\crm-cad\python.exe'
$run = Join-Path $repo ('results\crm_hs\CRM_HS_v20261201.1_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
$oldReport = $env:CONDA_REPORT_ERRORS
try {
    $env:CONDA_REPORT_ERRORS = 'false'
    & $conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/run_pipeline.py `
        --data $data --step $step --output $run --components all `
        --cad-python $cadPython --cad-conda-env crm-cad --conda-exe $conda `
        --grid 65 --reverse-count 500 --heartbeat 30 --build-timeout 900 --validate-timeout 1800
    $exitCode = $LASTEXITCODE
} finally {
    $env:CONDA_REPORT_ERRORS = $oldReport
    if (Test-Path -LiteralPath $run) {
        $zip = Join-Path $HOME ('Downloads\' + (Split-Path -Leaf $run) + '.zip')
        Compress-Archive -LiteralPath $run -DestinationPath $zip -CompressionLevel Optimal
        Write-Host "Result ZIP: $zip"
    }
}
Write-Host "Pipeline exit code: $exitCode"
```

個別部品のみを実行する場合は `--components fuselage` 等を指定する。タイムアウトは秒単位、検証の全機段階のみ部品上限の6倍。`--resume` は同一 `$run` を指定し、入力全ファイル・生成コード・grid・モデルとサンプルのSHA256が一致する部品だけを再利用する。検証は再実行し、以前の出力・ログ・マニフェストは `.previousN` 等で保持する。形状診断がFAILでもプロセスが正常終了すれば他部品の診断を続ける。生成できなかった部品があれば統合しない。コンソールはステージとハートビート、各 `logs/build_*.log` は断面/API単位のSTART/END、`components/<part>/timings.csv` は完了したAPIの時間を記録する。別のPowerShellで `Get-Content -LiteralPath '<log path>' -Tail 20 -Wait` を実行すれば処理位置を確認できる。ハートビートだけで正常進捗とは判断しない。

単体生成CLIも利用可能:

```powershell
conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/build_model.py --data $data --component fuselage --output results/crm_hs/fuselage_trial --grid 65
conda run --no-capture-output -n crm-cad python -u tools/crm_hs/validate_geometry.py --step $step --data $data --candidate results/crm_hs/fuselage_trial --output results/crm_hs/fuselage_validation --reverse-count 500
```

全機を手動統合する場合は6つの単体候補がある親フォルダを `build_model.py --component all --parts <components>` に渡す。旧 `--component all` の逐次一括生成は廃止。v20261130.1 の候補は新しい入力・サンプル指紋を持たないため新CLIの再利用対象外（旧結果はそのまま保全）。CAD再抽出は不要だが元STEPは形状検証に必要。新規出力は上書きしない。OCPを既存OpenVSP環境やpyprojectの必須依存に追加しない。

## 8. V&Vと受入基準（暫定）

全長・最大翼幅0.01%、全高・水平尾翼最大幅・胴体円筒径0.05%。主翼、尾翼、ナセル内外面、パイロンはRMS 5 mm / P95 15 mm / サンプルMax 30 mm、胴体は10/30/60 mm。両方向ごとに判定。翼弦長0.05%、翼型断面RMS 0.05%局所翼弦長、捩り0.05°、最大翼厚比0.05 percentage point、後縁厚誤差 max(原寸法5%,1 mm)、流路入口・出口・最小断面面積0.5%、左右鏡像対応点0.1 mm。正式濡れ面積は露出分類・積分収束後に0.5%を暫定目標とする。前縁、後縁、翼端、リップ、接合線を別途検証。測定の離散化誤差は目標誤差より十分小さくし、感度を記録する。閾値はNASA公式公差ではない。変更は理由と承認を記録し、合格させる目的の事後変更は禁止。

試験ゲート: (0)入力・CAD分類・寸法・ハッシュ、(1)主翼単体、(2)尾翼、(3)胴体、(4)WBT接合、(5)ナセル、(6)パイロン、(7)WBNPH全機・左右対称、(8)CompGeom/VSPAERO Geometry/6分力smoke、(9)保存・再読込・画像目視・公開切替。形状合格と解析機能合格を分ける。空力の物理妥当性（M0.85衝撃波・造波抵抗など）は独立研究。各試験でPASS/FAIL/NOT_RUN/NOT_VERIFIED/MANUAL_REQUIRED/TIMEOUT/NOT_APPLICABLEを記録する。

オフライン試験: 単位、翼型の正規化と逆変換、捩り符号、後縁厚、対称座標、出典・ハッシュと補完ラベル、誤差集計。小さな合成データで実施。ネイティブ試験: パラメータ設定、保存・再読込、正解座標への投影、全機Geom/Set/手動基準量、貫通流路、CompGeom、Group対応。ネイティブ実行は独立プロセス、タイムアウト・ログ保持。CADの全データを標準テストの必須fixtureにしない。

## 9. 変更管理と完成条件

公開切替時に旧CRM-HS一式をCRM-HS-legacyへ移動し、新版をCRM-HSに配置する。旧解析結果・画像を新版の実績と誤認させない。Boeing_777-9x_mod、Visibility、コンポーネント6分力の既存実装は無関係なため変更しない。READMEには生成手順・利用法へのリンク、VERIFICATIONには実際に完了した試験とログへのリンクだけを追加する。CRM専用ツールの更新では汎用パッケージの版番号を変更しない。ZIPの .3 は実装スナップショット番号であり、正式モデルの版ではない。

完成条件: 公式入力・抽出データ・生成コードから全機を再生成可能、全機形状の合否根拠、ナセルの内外面と解析用貫通の確認、既存VSP APIで再読込・解析、正式図の目視、未検証/近似/補完箇所の説明。ネイティブ実行なしに「検証済み」としない。

## 10. 実装スナップショット v20261130.1 の実績と残課題

3本のCLI、61面の幾何学的識別情報 `tools/crm_hs/face_signatures.json`、抽出済み5部品データと独立CAD評価点 `reference_samples.npz`、オフライン・ネイティブ試験を収録した。元CAD・論文のバイナリは収録していない。既存の汎用Python API、旧モデル、既存解析結果は変更していない。

実ファイルのCAD抽出は完了。STEP/IGES各61面の外接座標対応を確認したが、厳密な曲面間距離・露出分類は未確定。主翼26断面、水平尾翼11断面、胴体95断面、ナセル内外面各41リングおよびリップ25リング、パイロン27断面を収録。主翼根の2断面、胴体の一部およびパイロン閉断面は補完候補であり、公式形状の確定値ではない。ナセルの共通直線軸への中心最大偏差は54.55 mmで、BOR合否は未確定。現実装ではSTACK_LOOPを試作候補とする。出口接続、シール、各部品の内部/露出判別、局所形状・面積・接合検証、サンプリング収束は残課題。

実行環境にOpenVSP 3.50.5ネイティブAPIがないため、VSP3生成、パラメータ読み戻し、再読込、双方向VSP/CAD距離、CompGeom、CFD Mesh、VSPAERO、6分力、実モデル画像確認は未実施。CFD Mesh・VSPAERO・局所受入検査の自動化も未完成。検証CLIは診断値のみを出し、正式合格を自動宣言しない。既存のCRM-HS.vsp3は旧近似モデルのまま。候補生成後に主翼から順次確認する。

詳細な実測値・状態・ログは [検証記録](../examples/models/CRM-HS/validation/README.md) に記載する。


## 11. v20261130.3 の改訂（v20261130.1 Windows実行に対する対策）

### 原因と対策

v20261130.1 の Windows 実行（添付 `CRM_HS_v20261130.1_retry_20261130_223312_139.zip`）は CAD抽出・主翼生成を完了、全機胴体処理を約26分後に手動中断。自然クラッシュと断定しない。主翼 CAD→VSP RMS 1.928 mm、P95 2.837 mm、Max 44.800 mm。逆方向RMS 1.162 mは主翼根側に集中したが、単純Y閾値で除外しない。翼胴接合と翼端に実際の局所誤差が残る。

- `allocate_sections`：OpenVSP 3.50.5 `FuselageGeom.cpp::InsertXSec` の中間挿入と直前断面コピーを踏まえ、最大の有効区間を二分する。鼻先POINTを仮ellipseへコピーしないよう最初の区間を候補から除外する（最終CAD位置は変更しない）。STACKは `StackGeom.cpp::InsertXSec` の相対位置コピーを利用し、STACK_FREEの既定の正XDelta内側ellipseをコピー、XAbsで仮位置の単調性を検証。WINGは従来のSplitWingXSecを維持。
- FUSELAGEはFUSE_FREEで全位置をまとめて設定し、確定後に断面形状・点列を設定。7円形断面はネイティブSetXSecWidthHeightを維持。最後にFUSE_MONOTONICとTess_Wを設定、読み戻す。STACKは全絶対位置を設定し、断面形状・点列を設定、ナセルのみSTACK_LOOPへ。隣接リング中心の重複を拒否し、意図された始終点一致は許容する。内在するAPI更新を省略できるとは仮定しない。
- `assign_parms`/`check_parms`で既存`set_checked`の責務を分離し、FUSELAGE/STACKは必要境界で`UpdateGeom`、WINGの既存Driver連動は維持。断面数・点数、元CAD、形状公差、旧モデルは変更しない。
- `run_pipeline`：各部品を別プロセスで生成・保存・再読込・計測。`run_native_pytest.execute_command`を再利用。生成済みVSP3をInsertVSPFileで統合、同じgridの対応座標が0.1 mm以内であることを確認（形状・順序が一致しなければ失敗として候補を保持）。タイムアウト・診断結果・実行ステータスを区別する。
- `validate_geometry`：全評価点の旧診断は保持。全機時に他部品のサンプリング曲面を三角形化し、閉じたサンプル殻に限り二方向のレイ交差偶奇判定で内部候補を分類。5 mm近傍の三角形外接箱は保守的にjunctionとし、開いた殻・不一致はunknown。ナセル内面Face 54/56への最近接はflowpath候補（貫通の証明ではない）。単体は相手部品がないため全逆方向点をunknownとする。順方向は全CAD点を残しFace別統計を出す。元点・距離・分類・理由・Face・領域別点数/面積比推定をNPZ/JSONに保存。CDFは面積重み付きに統一し、局所誤差図を追加。

### 未検証と次の段階

サンプリング殻の閉鎖検査は自己交差のない厳密CADソリッドの証明ではない。内部/露出分類は診断用であり、メッシュ収束、CADトリム面の露出、交差部、独立局所特徴、流路面積、正式濡れ面積、解析メッシュ、VSPAERO適合性は未検証。Y座標による除外・公差緩和は行わない。主翼Cap・翼胴接合の具体的フィッティングは新しいネイティブ測定結果を得てから実施する。ネイティブAPIでの性能改善と全機生成の成功をこの版で保証しない。正式受入は引き続きNOT_VERIFIED。

## 12. v20261201 — 少数断面再構築（実装・残課題）

基準 v20261130.4。旧 `radial_ring` と密断面の胴体・ナセル・パイロン生成を廃止した。既存の主翼・水平尾翼データ、公式CAD評価点（seed 302）、汎用API、独立プロセス制御を維持。元STEP/IGESのSHA256は再照合し、STEPから3部品を新規抽出した。収録データは schema 2（aircraft/wing/tail の個別 schema は1）。`fit_samples.npz` は別seed 1201のCADサンプル。参照点と設計点の混同を防ぐため、既存CLIとの整合性を優先して同じdataフォルダ内に設計JSONと参照NPZを別ファイルとして保持する。

| 部品 | 初期試作 | 方針 |
|---|---:|---|
| 胴体 | 13 | 2 POINT、2 CIRCLE、4 GENERAL_FUSE、5 FILE_FUSE（局所例外64点）。GeneralFuseの2区間3次BezierをCAD切断面にフィット。Face 29基底面から補完、Sealの評価点は保持。|
| ナセル | 13独立リング＋閉鎖複製1 | CIRCLEを局所平面と中心にフィット。外面5、内面5、リップ3。BORは共通軸中心偏差の予備評価のみ。|
| パイロン | 6 | 5切断面＋上端補完1。局所WING・FILE_AIRFOIL。CAD曲線を保存、指定基底B-spline面から局所回復、翼弦方向の側面包絡と欠落部の有界補間。全ての補完露出は未確定。|

`fit_fuselage.py` のGeneralFuse式は OpenVSP 3.50.5 `XSecCurve.cpp` の `GeneralFuseXSec::UpdateCurve` に基づく。代表断面の上・側・下のPCHIP微分をSkinning初期値とし、`XSec.cpp` の `GetRib/GetScale/GetTanNormCrv` に従い区間幅と正規化を考慮。非等間隔の区間を同一U速度に固定しないため初期値はC0（方向を一致させるG1狙い、厳密な連続性は未証明）。円筒ではAngle/Slew/Curvature=0、All Sym。非円筒は上下独立・RL Sym。C1/C2と明示Curvatureを設定できるが一律適用しない。`StackGeom.cpp` の閉鎖・第1/最終断面のL側制約を考慮する。設計JSONの数値は初期推定であり、ネイティブの符号・正規化・曲面精度を未確認。

（旧版の履歴）当時は別途ネイティブ反復最適化を実装していたが、実運用では未使用。v20261202.1で廃止した。

検証: 従来の双方向距離と露出分類に加え、保存後のXSec数、断面タイプ、隣接法線の変化、胴体の逆向きUステップ、ナセル中間平面での流路面積診断を記録。断面ループを作れない場合はNOT_VERIFIED。入口・出口・最小流路面積、厳密な流路貫通性、曲率連続性、自己交差、真の露出面分類、接合線、解析用メッシュは未実証。BORの完全な曲面フィット、EDIT_CURVE/CST代替・独立フェアリング比較、断面位置の適応的追加/削減も今回の実装範囲外。

初回のネイティブ試験を優先し、旧95/106/27断面モデルを自動フォールバックさせない。失敗時は候補・ログを収集して個別に診断する。形状公差は変更しない。旧CRM-HS.vsp3は置換しない。


## 13. v20261201.1 — 局所形状・独立フェアリング修正

ベース: v20261201。前版fit0のWindows実績は `baseline_v20261201_fit0.json` に明示して保存。新候補の実測結果ではない。今回の設計データは公式STEPから再生成し、STEP/IGESのSHA256を照合した。IGESは今回再読み込みしていない。旧CAD参照点およびfit点をそのまま保持し、Face 10/21の点のみ fairing に移した（全座標・重み・Faceラベルの配列一致を確認）。主翼・水平尾翼の設計JSONはバイト一致。旧VSP3も変更なし。

| 部品 | XSec | 概要 |
|---|---:|---|
| Wing | 26 | 前版のまま |
| Horizontal Tail | 11 | 前版のまま |
| Fuselage | 9 | 基本円筒の独立化、局所CAD切断微分、機尾は幅1 mm・高さ1.230625 mのELLIPSEとFlat Capの試作 |
| Wing-Body Fairing | 5 | Face 10/21を基準に3内部断面・2 POINT端部。上側とトリムギャップは補完仮説 |
| Nacelle | 14 | 13独立リング＋複製。局所CAD isocurveから中心・半径・姿勢を含む微分、角度周期分岐、実端点Scale |
| Pylon | 6 | 面ごとの内外舷区分、trim優先、限定基底面補完。Face 37の下部接合を狙いZ=3.24 mへ1断面移動。上端補完は未確定 |

合計71断面、6 Geom。`BODY` SetはFuselageとWing-Body Fairingを含む。`WB/WBT/WBNP/WBNPH`にもFairingを含める。個別FUSELAGE/FAIRING Setを残す。断面増設は自動実施しない。

### Skinningと形状の修正

- FILE_FUSEの周方向を4象限ごとに等数再サンプル。Right/Bottom/Left/Top index=0/16/32/48、鏡像対応を保証する入力点列。実曲面の鏡像一致は要ネイティブ確認。EDIT_CURVEへの置換は今回は未実装。
- 胴体/Fairingの局所微分は、代表断面周辺±0.04 mと±0.08 mのCAD切断を比較。不安定ならPCHIPへ明示的にフォールバック。D1/D2の厳密な基底変換ではない。機尾はFace 29基底面の縮退境界から高さ・中心を取得し、片側差分で端点勾配を推定。非円筒のC0/G1初期値を維持し、C1/C2および非ゼロCurvatureを強制しない。
- ナセルのAngleは物理的に同一方向の±180°跨ぎを±360°の許容範囲で連続化。周方向巻き数が不適切な場合は拒否。SlewのBottom/Left符号反転を明示。端点L側はそれぞれの実隣接区間で正規化。リング姿勢変化を含む微分の初期値。出口の自由条件は維持。ネイティブの継ぎ目微分一致は未実証。
- パイロンは観測された側面を優先し、未観測側のみ限定した基底面を利用。補完点の出典と二側カバレッジを保存。`--pylon-blend` は前後縁勾配に基づく明示的Wing Blendingの実験スイッチ（既定OFF）。形状精度を保証しない。低い断面の二側情報が不足するため、補完と接合は重点検証事項。
- （旧版の履歴）ネイティブ反復最適化機能はv20261202.1で廃止した。

### 検証と残課題

- `candidate_samples.npz` に順方向のネイティブ投影足も保存。全機検証で他Geomに埋もれる足を診断分類し、内部点/未分類点を隠して外部合格としない。全距離は保存する。`summary.json` の `forward_target_regions`、`forward_squared_error_fraction_by_face`、`logical_groups.body` を確認する。BODY集計は対応面/Geomの面積重み付き集約であり、厳密な外部Boolean unionの最近接距離ではない。
- 旧胴体の許容値10/30/60 mmを胴体とFairingの両方に適用。元の形状公差を緩和しない。6部品が生成できた場合のみ全機統合する。
- 今回の環境にOpenVSP native APIなし。新候補の実際のVSP3、Skinningの符号/微分一致、機尾Capの健全性、Fairingの接合線・法線・隙間・交差、パイロンの内部補完、ナセル貫通性、性能、CompGeom/CFD Mesh/VSPAEROはNOT_RUN/NOT_VERIFIED。独立Fairingと一体型とのネイティブ比較も未実施。旧VSP3を置換しない。

旧版の実行履歴。現行の実行方法は第14節を参照。

## 14. v20261202.1 — 自動フィッティング＋設計意図による調整

二段階に限定する。CADの断面抽出・GENERAL_FUSEの数値近似等は第1段階の自動フィッティングとして維持する。第3段階としてのネイティブ反復探索 `refine_skinning`、`--fit-evals`、探索履歴とその出力機能は廃止した。従来の実測モデルの `fit_evals=0` / `fit_report=null` は履歴証拠であり、現行CLIではない。Wing Blendingは既定OFF。自動的な候補選別は行わない。

### 第1段階：固定CAD初期設計

`examples/models/CRM-HS/data/` の全ファイルは v20261201.1 と同一。既存の公式CAD・独立評価点・shape seed を維持する。再抽出する場合は既存 `extract_geometry.py` を利用できるが、手動設計は特定のseedに紐づくため、再抽出して値が変わった場合は意図的に再レビューすること。独立fit点は既存計測資料として保持し、新たな反復探索には使用しない。元の初期生成スクリプトには、機尾の最大幅点の微分という既知の限界がある。今回は第2段階の明示的な置換で修正する。初期seedを成功済みの実測結果と比較できるように保つためである。

### 第2段階：手動の設計意図

`design_intent/manifest.json` に変更理由、初期seed全ファイルのハッシュ、最新実測全機VSP3のSHA256、変更する部品、維持する部品を明記する。`fuselage.json` と `fairing.json` はレビュー対象となる完全な部品設計値。Pythonはその値を決定論的に適用するだけで、ネイティブ曲面を反復最適化しない。JSONのハッシュはLFに正規化（GitのCRLF対応）、NPZはバイト同一。レビュー済み変更値を更新する場合はmanifestの対象ハッシュも意図的に更新する。旧VSP3のXML編集やID依存の書換えは行わない。

- Fuselage: 9断面のまま、61.8 mと機尾65.097228 mの微分のみを変更。Face 29の基底面を実際に切断し、幅が退化する境界の最大幅位置ではなく正規化高さ0.5の対応点を使用。機尾Right側Angle -8.066→-26.341 deg、Slew 73.413→-4.170 deg、Strength 3.390→1.072。有限高さのELLIPSEは保持。9断面の他の位置、形状、円筒部を変更しない。非単調な膨張の抑制はネイティブ検証が必要。
- Fairing: 独立FUSELAGEを維持。前後端のPOINTを半径3.0388 mの円筒内の有限円形断面とFlat Capに変更（半径方向60 mmの埋没余裕は設計仮説）。元の25/31.5/38 mに加え、前後遷移23/40 mを明示的に追加。7断面、全機73断面。Face 10/21の実際の径方向断面を採用。上側は基準円筒内部に戻す。翼による欠落角度区間は暫定的な線形補完であり、埋没の証明ではない。中間断面は96点FILE_FUSE、4象限対応を維持。周方向Slewは0を試験値とし、端点は軸方向接線。CADの法線角度差を正確に再現する保証なし。重複体積、閉殻、露出、交差線を検証すること。
- Wing、Horizontal Tail、Nacelle、Pylon: 設計ファイルはバイト一致で保持。ナセルの内面形状・継ぎ目を不用意に変更せず、実微分を測る。パイロンはOFFを基準に、局所接合の形状表現を次に判断する。

### 現行CLI（Windows、既存conda環境）

PowerShell例（リポジトリを更新してから実行。結果はOneDrive外の新規ディレクトリに作成）。

```powershell
$repo = Join-Path $HOME 'OneDrive\Documents\OpenVSP'
Set-Location $repo
$conda = Join-Path $HOME 'miniconda3\Scripts\conda.exe'
$cadPython = Join-Path $HOME 'miniconda3\envs\crm-cad\python.exe'
$step = Join-Path $HOME 'Downloads\CRM03_DPW4_wbt_ih+0_n+p_v04.stp'
$run = Join-Path $env:LOCALAPPDATA ('OpenVSP\results\crm_hs\CRM_HS_v20261202.2_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
$seed = Join-Path $repo 'examples\models\CRM-HS\data'
$intent = Join-Path $repo 'examples\models\CRM-HS\design_intent'
$data = Join-Path $run 'data'
$env:CONDA_REPORT_ERRORS = 'false'
& $conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/apply_design_intent.py --data $seed --intent $intent --output $data
if ($LASTEXITCODE -ne 0) { throw 'Intent application failed' }
& $conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/run_pipeline.py --data $data --step $step --output (Join-Path $run 'pipeline') --components all --cad-python $cadPython --cad-conda-env crm-cad --conda-exe $conda --grid 65 --reverse-count 500 --heartbeat 30 --build-timeout 1800 --validate-timeout 1800
$rc = $LASTEXITCODE
Compress-Archive -LiteralPath $run -DestinationPath (Join-Path $HOME ('Downloads\' + (Split-Path $run -Leaf) + '.zip'))
if ($rc -ne 0) { throw "Pipeline failed: $rc" }
```

以前の `Run_CRM_HS_v20261201*.ps1` は廃止したCLI引数を渡すため使用不可。初期seedのみ比較したい場合は `run_pipeline.py --data $seed` を別出力へ実行する。前版の候補のFingerprintを書換えて再利用してはならない。

### 検証

新たに実曲面からナセル継ぎ目の `CompTanU01/CompNorm01` を2つの片側オフセットで取得（`nacelle_seam.json`）。基本胴体の後胴断面幅・高さをサンプル面切断から比較。全機時はBODYのCAD点を元の割当Geomだけでなく他方へも投影し、両投影足の埋没分類を保持。単純minと、露出/junctionと分類された候補足のみの距離・未解決点数/面積率を区別する。これは厳密な露出Boolean和集合への最近接投影ではない。内部点を無視した合格判定を禁止する。既存の部品別曲面距離・公差は変更しない。JSONの置換で一時PermissionErrorが発生する場合は上限付きリトライを実施。

新しい設計値・CAD切断結果は `validation/design_intent_evidence_v20261202.1.json` と断面比較画像を参照。今回はネイティブOpenVSP環境なし。調整後のVSP3、厳密な交差線、接合の健全性、解析適合性は未検証。正式モデル `CRM-HS.vsp3` は変更せず、結果をNOT_VERIFIEDとする。

### v20261202.2 統合版

基準を v20261201.2 に変更し、v20261202.1 の CRM-HS の二段階設計を再適用した。多点From Point視認性解析の実装・Notebook・テストを保持する。CAD seed、Design Intentの数値、manifestの設計リビジョン v20261202.1 および当時の証拠ファイル名は変更しない。新たなCAD抽出・ネイティブ形状生成は行っていない。上記の実行例が現行CLIである。

## 16. v20261202.3 — ソース準拠の独立Skinning検証と設計意図の調整

OpenVSP 3.50.5の添付ソースと同梱Code-Eli/Eigenを使用し、ネイティブAPIを使わず限定的なC0・両端一階微分拘束区間を再構成した。既存のWindowsネイティブ曲面座標との最大差は後胴2区間4.28e-14 m、Fairing全4区間2.17e-13 m、Nacelleの接線拘束済み10区間1.42e-14 m。曲面生成を完全に再実装したわけではない。端面Cap、自由微分、C1/C2、WING、CSGは未検証。研究用の独立C++ハーネスは公式ソースを変更しない。生産用Python・APIの依存関係にも追加しない。

基本胴体の前回手動調整値は維持。Face 29のX>=53 mの同一評価点で独立三角形距離RMS85.510→38.397 mm、最大529.265→218.532 mm。全胴体の値ではない。Fairingは独立Geomを維持し、Right/Leftの幾何学的ランドマークを最大幅点から円筒中心高さへ固定。7断面の対応修正のみでRMS62.550→44.395 mm。さらに実測の張り出し定常領域の28/34 mを明示し9断面とする候補で27.664 mm、最大130.216 mm。細分化後27.630/129.862 mm。接合と形状精度の正式合格ではない。基本胴体9、Fairing9、全機75断面/6 Geom。ナセルとパイロンの設計値は維持。自動フィッティング＋設計意図の2段階構成、独立反復最適化廃止を維持する。

再現コード、比較候補、CAD切断点、実測比較と評価ログ: `examples/models/CRM-HS/validation/offline_skinning_v20261202.3/README.md`。通常のネイティブ実行方法は第14節のCLIを使用（出力名のみv20261202.3等へ変更）。旧PowerShellスクリプトは版固有のハッシュ照合があるためそのまま使用しない。正式VSP3は未変更、NOT_VERIFIED。


## v20261202.4 — C0曲面再構成とDesign Intent候補

基本胴体11断面、独立Fairing9断面、ナセル14断面（全機77断面）。従来の自動フィッティング入力を維持し、明示的なDesign Intentだけを更新。ナセルのソース準拠曲面距離は暫定基準内、胴体とFairingは未達。パイロンは変更なし。研究記録は `examples/models/CRM-HS/validation/offline_skinning_v20261202.4/README.md`。正式受入はNOT_VERIFIED。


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
