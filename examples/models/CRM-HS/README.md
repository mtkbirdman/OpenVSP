# CRM-HS（既存近似モデル）

このディレクトリは従来の近似モデルを保持しています。NASA公式High-Speed CRMのWBNPH・公称1G巡航形状として検証されたものではありません。VSP3のVehicle名はB777-9xで、垂直尾翼と別体翼胴フェアリングを持ち、ナセル・パイロンはありません。同梱の.vspaero/.polar/viewも旧モデルのものです。

公式CADからの再構築計画は [CRM-HS実装仕様](../../../docs/CRM_HS.md) を参照してください。正式版の受入後、旧モデル一式をCRM-HS-legacyに移動する予定です。現時点では従来パスとモデルを変更していません。

## v20261130.1 の追加

`data/` はNASA公式v04 CADから抽出した新モデル用の候補データです。旧VSP3・旧解析結果とは別のデータです。`validation/` はCAD抽出の実績であり、VSP3の検証結果ではありません。

[実行手順](../../../docs/CRM_HS.md#7-実行インターフェースv202612011) と [検証記録](validation/README.md) を参照してください。ネイティブAPIが利用できる環境で、まず `build_model.py --data examples/models/CRM-HS/data --component wing --output results/crm_hs/wing_trial` を実行してください。全機生成・受入試験の完了前には旧モデルを置換しません。

## v20261130.3

単体生成・保存、独立プロセスでの全機統合、断面/APIの進捗計測、再開、分類別診断を実装。通常は `tools/crm_hs/run_pipeline.py` を使用する。元CAD・抽出データ・旧モデルは変更していない。ネイティブでの実測は未実施。

## v20261201

旧密断面入力は廃止し、新しい `data/` の schema 2 を使用する。胴体13、ナセル14（13独立＋閉鎖複製）、パイロン6断面。主翼・水平尾翼は変更しない。ネイティブ試作前の設計値であり、精度・生成成功は未確認。実行・保存・検証は `run_pipeline.py`。当時の追加探索機能は現行版で廃止。旧 `.vsp3` は従来モデルのまま。


## v20261201.1（現在の候補データ）

schema 3必須。基本胴体9、独立Wing-Body Fairing 5、ナセル14、パイロン6断面。主翼26、水平尾翼11は変更なし。6 Geom/71断面。CAD再抽出と旧参照点の保持を確認したが、この版のネイティブVSP3は未生成。旧VSP3は置換しない。通常は `run_pipeline.py --components all` で6部品を生成・統合する。当時の初回設定は追加探索なし・Blending OFF。詳細は [実装仕様](../../../docs/CRM_HS.md)。

## v20261202.1：二段階の設計

初期 `data/` は前版のまま、`design_intent/` の明示値を `apply_design_intent.py` で新規データディレクトリに適用し、既存 `run_pipeline.py` で生成・検証する。ネイティブ反復最適化を廃止。基本胴体9、独立Fairing7、主翼26、水平尾翼11、ナセル14、パイロン6の計73断面/6 Geom。変更は後胴の終端微分とフェアリングに限定。新しいネイティブVSP3は未生成。詳しいコマンドと注意事項は [実装仕様第14節](../../../docs/CRM_HS.md)。

## v20261202.2：統合版

v20261201.2 の多点From Point機能を保持し、v20261202.1 の設計意図・CRM生成処理を再適用した。設計値は変更なし。現行コマンドは [実装仕様第14節](../../../docs/CRM_HS.md) を参照。

## v20261202.3：ソース準拠の事前検証

独立Fairingの周方向対応を固定し、CADの張り出し定常領域に28/34 mの断面を配置した9断面候補をDesign Intentに収録。全機75断面。基本胴体の前回調整値、初期CADデータ、ナセル・パイロン等は保持。ネイティブVSP3は未生成。研究用のソース準拠曲面再構成と比較記録は [offline_skinning_v20261202.3](validation/offline_skinning_v20261202.3/README.md)。実行CLIは[実装仕様](../../../docs/CRM_HS.md)参照。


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
