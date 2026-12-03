# ONERA垂直尾翼 B4 ― ネイティブ同等性検証

対象：OpenVSP 3.50.5、リポジトリ v20261203.4。**保存済みWindowsネイティブ座標との再比較は合格、新規ネイティブ実行による再検証待ち。** 既存の正式 `CRM-HS.vsp3`（6 Geom、105 XSec、形状リビジョン v20261202.10）は変更しない。この工程では垂直尾翼単体を生成する。全機への追加、Tessellationの調整、CompGeom、CAD全域検証、VSPAEROは対象外。

## 1. 固定設計

`examples/models/CRM-HS/vertical_tail/` に前段階の研究成果の設計値・翼型をバイト同一で維持する。固定UV参照座標はv20261203.4で独立再生成した。設計の再最適化は行わない。

- 4設計断面、1 FileAirfoil、1前縁Blending区間、2 Strength。Z=7.858433183、8.638553921、9.073、18.420684701848987 m。WINGのローカル+Yを機体+Zへ回転（X_Rel_Rotation=90°）、対称コピーなし。
- XSec index 1 の OutLEMode=BLEND_MATCH_IN_LE_TRAP、OutLEStrength=1.1669203464263025。index 2 の InLEMode=BLEND_MATCH_OUT_LE_TRAP、InLEStrength=0.9525459727383871。その他の前後縁ModeはBLEND_FREE。
- 翼根FLAT、翼端ROUND_END_CAP、CapUMaxLength=0.498667714927624、Offset=0、Strength=1、SweepFlag=1。翼端局所RMSは5 mmの暫定目標を超過している（正方向5.994 mm、逆方向6.827 mm）。キャップの追加設計は保留。
- `manifest.json` は固定入力のハッシュ、元研究ZIPのハッシュ、既存モデルのハッシュを保持。`native_reference.npz` は独立再構成による102,465点。実機APIの結果ではない。

## 2. Windows：単体ネイティブ同等性検証

リポジトリルートで、既存の `vsppytools.3.50.5` 環境を使用する。CADソフト・C++コンパイラ・VSPAERO実行ファイルはこの工程には不要。

```powershell
conda activate vsppytools.3.50.5
$parent = Join-Path $env:LOCALAPPDATA 'OpenVSP\results\crm_hs\vertical_tail'
New-Item -ItemType Directory -Path $parent -Force | Out-Null
$out = Join-Path $parent ('native_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
python -u tools/crm_hs/vertical_tail/verify_native.py --output $out
$code = $LASTEXITCODE
Write-Host "Exit code: $code; output: $out"
```

新規出力ディレクトリはリポジトリ外に指定する。既存ディレクトリへの上書きは行わない。既存正式モデルのハッシュ、固定入力、OpenVSPバージョンを確認し、既存 `build_model.py::build_wing()` によって単体を生成する。最終Update後のアクティブパラメータと、保存・再読込後の設定値を照合する。

| 出力 | 内容 |
|---|---|
| `native_equivalence.json` | 工程の状態・実測時間・有効パラメータ・3比較の領域別RMS/P95/最大位置差・最大UV・差分ベクトル |
| `Vertical_Tail_B4_candidate.vsp3` | ネイティブ生成済み単体候補（保存工程まで完了した場合） |
| `native_before.npz` | 保存前の固定UV座標（取得済みの場合） |
| `native_samples.npz` | 保存前後の固定UV座標（再読込測定完了時） |

3比較は、生成直後 vs 独立再構成、再読込後 vs 独立再構成、再読込後 vs 保存前。いずれも同じU/W座標での三次元位置差を比較し、全点最大1e-8 m以下を合格とする。領域境界は隣接する両方の集計に含める。CAD距離公差とは別の基準。

終了コード0/PASSEDは全3比較の合格、1/FAILEDは数値不一致、2/ERRORはPythonで検出できたエラー。ネイティブプロセス異常終了時は `RUNNING` のまま残ることがあるので、OSの終了コード・コンソールログと併せて判定する。処理成功のみで合格とはしない。結果ZIPには出力ディレクトリ全体とコンソールログを含めること。

## 3. 独立再構成の再実行（必要時）

Linuxでの例（C++17対応g++、NumPy、SciPy、配布されたOpenVSP 3.50.5ソースZIP）。既存再構成のライブラリ準備処理を共用する。

```sh
python tools/crm_hs/vertical_tail/independent_reference.py --openvsp-source /path/to/OpenVSP-OpenVSP_3.50.5.zip --output /tmp/crm-vt-replay
```

既存参照データを更新せず、新規座標と比較JSONを出力する。事前にビルドしたハーネスを使う場合は `--exe PATH`。`wing_blend.cpp` は同一翼型、ゼロTwist/Dihedral、前縁のみのBlendingに限定したソース由来の再構成である。一般的なWingGeomの再現器ではない。翼端比較の研究データにはROUND_EXT系も含むが、採用候補はROUNDのみ。

## 4. v20261203.2の検証実績

- 新規オフライン試験：8件合格（ネイティブ処理のモックによる保存・再読込報告試験2件を含む）。全オフライン回帰試験：204件合格、38件選択除外。
- 公式3.50.5ソースZIPから再コンパイルしたB4の102,465点は保存済み独立参照と最大差0 m。
- 既存6 Geomの独立再構成69,561点も保存済み参照と最大差0 m。
- ネイティブAPI未導入のためWindows試験未実行。独立再構成間の再現性はネイティブ同等性の証明ではない。全機VSP3はまだ生成しない。

## 5. v20261203.3の文書統合

CRM_HS_Documents_v20261203.2の6文書を基礎として、垂直尾翼関連の記述を4文書に追記した。固定設計、参照座標、ネイティブ検証コードはv20261203.2から変更していない。配布ZIPのルートにある `apply_and_verify.py` は、改訂済み文書を含むv20261203.1からの更新、オフライン試験、Git更新、単体ネイティブ検証と結果ZIPの保存を行う。

## 6. v20261203.4の断面座標整合化

設計データの第2断面には前後縁のZ座標に約1 nmの差があった。ネイティブ生成は前縁のスパン方向座標を使用するため、限定条件（平行断面、ゼロTwist/Dihedral）の独立再構成でも前縁の座標を共通に使用する。入力差が10 nmを超える場合はエラーとする。入力データ、Strength、キャップ、ネイティブ生成コード、受入基準は変更しない。

公式3.50.5ソースZIPのCode-Eli/Eigenから再コンパイルし、独立参照座標を再生成した。v20261203.3のWindows実測ZIP `CRM_HS_Vertical_Tail_Native_Verification_20261203_210641_226.zip` の保存前・再読込後の座標を新参照と比較した最大差は各2.34614105920633e-10 m、保存前後差は0 m。すべて1e-8 m以下である。詳細と元ZIPのハッシュは `offline_verification.json` に記録する。これは保存済み実測座標の再評価であり、v20261203.4の新規ネイティブ実行ではない。

配布ZIPルートの `apply_and_verify.py` はv20261203.3のクリーンなmainを更新し、オフライン回帰試験、Git反映、ネイティブ再実行、結果ZIPの保存を行う。既存 `design_intent` ディレクトリがある場合は更新前に停止する。翼端局所CAD RMS超過、全域CAD検証、全機統合、空力検証は引き続き未完了。
