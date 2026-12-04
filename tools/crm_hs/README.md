# CRM-HSの再生成・検証

基本形態（`CRM-HS.vsp3`）は、`examples/models/CRM-HS/data/`の最終断面データからOpenVSP 3.50.5で再生成する。`build` は形状生成、曲面分割の調整、公開モデルとの比較を行い、`validate` は公式CADとの距離を評価する。再生成物と検証結果は別ディレクトリへ出力する。

## 1. 環境と再生成

リポジトリルートでWindows PowerShellを使用する。OpenVSP 3.50.5のPython APIを導入したConda環境を用意する。以下の例では環境名を`vsppytools.3.50.5`とする。

```powershell
$env:PYTHONPATH = Join-Path (Get-Location) 'src'
$env:MPLBACKEND = 'Agg'
$conda = Join-Path $HOME 'miniconda3\Scripts\conda.exe'
$out = Join-Path $env:LOCALAPPDATA ('OpenVSP\results\crm_hs\rebuild_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
& $conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/run_pipeline.py build --output $out
if ($LASTEXITCODE -ne 0) { throw 'CRM-HS rebuild failed; inspect stage_status.json and logs.' }
```

| 出力 | 内容 |
|---|---|
| `geometry/CRM-HS-candidate.vsp3` | 形状検証用モデル（分割調整前） |
| `final/CRM-HS.vsp3` | 主翼Tess_W=33を基準に分割調整したモデル |
| `final/equal_tess_report.csv` | Tessellation調整結果 |
| `verification/verification.json` | 公開モデルと再生成モデルの曲面座標・構成・分割設定の比較 |
| `stage_status.json`、`*.log` | 工程の実行結果 |

再生成の同等性は、同じ曲面パラメータU、Wにおける三次元座標、Geom・XSec・Setの構成、分割設定で判定する。ファイル内のIDなどが保存時に変わる可能性があるため、SHA256は公開済みファイルの識別に使用する。工程ごとの既定タイムアウトは7,200秒で、30秒ごとに稼働状況を出力する。PCはAC電源に接続し、実行中に手動スリープしないこと。

## 2. 詳細なCAD距離評価（必要時）

`crm-cad` 環境（OCP、NumPy、SciPy、Matplotlib）と公式DPW4 v04 STEPを用いる。最終モデルとの再生成比較が成立した場合、保存済みCAD検証結果を参照できる。新たな形状を評価する場合は以下を使用する。

```powershell
$step = Join-Path $HOME 'Downloads\CRM03_DPW4_wbt_ih+0_n+p_v04.stp'
$cad = Join-Path $HOME 'miniconda3\envs\crm-cad\python.exe'
$val = Join-Path $env:LOCALAPPDATA ('OpenVSP\results\crm_hs\validate_' + (Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
& $conda run --no-capture-output -n vsppytools.3.50.5 python -u tools/crm_hs/run_pipeline.py validate --model (Join-Path $out 'geometry\CRM-HS-candidate.vsp3') --step $step --cad-python $cad --cad-conda-env crm-cad --conda-exe $conda --output $val --extended
if ($LASTEXITCODE -ne 0) { throw 'CRM-HS validation process failed.' }
```

基本の評価はCADとOpenVSP曲面の双方向距離を計算する。`--extended`を指定すると独立評価点、翼根・翼端・パイロン接合部の評価、CompGeom全10ケースを追加する。処理の終了コードは実行結果を表す。各評価の公差適合は出力された検証結果で確認する。CADのハッシュと評価条件は [最終検証記録](../../examples/models/CRM-HS/validation/README.md) を参照。正式モデルに対するCompGeom単独評価は `finalize_model.py compgeom --model PATH --out NEW_DIRECTORY --case all` で実行できる。

## 3. 独立再構成

OpenVSP 3.50.5ソースZIPとC++コンパイラ、NumPy/SciPyを用意する。Linuxでの実行例：

```sh
python tools/crm_hs/reconstruction/replay.py --openvsp-source /path/to/OpenVSP-OpenVSP_3.50.5.zip --output /tmp/crm-replay --compiler g++
```

最終断面から、指定された曲面パラメータU、Wに対応する69,561点を再計算し、保存済み参照座標と比較する。対応範囲は主翼・水平尾翼の側面とROUND_END_CAP、パイロンの側面とFLATキャップ、および胴体・フェアリング・ナセルの採用Skinning条件の側面。胴体型キャップ内部は評価対象外である。

## 4. CADからの初期断面抽出

`extract_geometry.py` と `fit_*.py` は、公式CADの面識別・平面交差・輪郭処理・初期断面フィッティングに利用するコードである。`extract_geometry.py --step PATH --iges PATH --output NEW_DIRECTORY` を `crm-cad` 環境で使用する。対象CAD固有の面番号と断面配置を含む。抽出した断面は新しい形状設計の初期値として使用する。完成モデルの再生成には第1節の手順を使用する。一般化できる設計知識は [CAD_TO_VSP.md](../../docs/CAD_TO_VSP.md) に示す。

## 5. ONERA垂直尾翼

垂直尾翼付き派生形態（`CRM-HS-VT.vsp3`）は、基本形態のVSP3を読み込み、4断面の垂直尾翼を追加して再生成する。既存6 Geomの再生成は不要である。単体・全機統合のネイティブ検証とCompGeomに合格し、幾何形状のサンプルとして配置済みである。翼端キャップの局所RMSは設定公差を超過している。

[垂直尾翼の検証・統合手順](vertical_tail/README.md)に再生成方法と検査条件を示す。再生成結果はリポジトリ外に保存する。公開済みVSP3および検証記録の上書きは行わない。
