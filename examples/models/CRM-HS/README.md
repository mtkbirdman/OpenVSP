# CRM-HS（既存近似モデル）

このディレクトリは従来の近似モデルを保持しています。NASA公式High-Speed CRMのWBNPH・公称1G巡航形状として検証されたものではありません。VSP3のVehicle名はB777-9xで、垂直尾翼と別体翼胴フェアリングを持ち、ナセル・パイロンはありません。同梱の.vspaero/.polar/viewも旧モデルのものです。

公式CADからの再構築計画は [CRM-HS実装仕様](../../../docs/CRM_HS.md) を参照してください。正式版の受入後、旧モデル一式をCRM-HS-legacyに移動する予定です。現時点では従来パスとモデルを変更していません。

## v20261130.1 の追加

`data/` はNASA公式v04 CADから抽出した新モデル用の候補データです。旧VSP3・旧解析結果とは別のデータです。`validation/` はCAD抽出の実績であり、VSP3の検証結果ではありません。

[実行手順](../../../docs/CRM_HS.md#7-実行インターフェース実装済みネイティブ未試験) と [検証記録](validation/README.md) を参照してください。ネイティブAPIが利用できる環境で、まず `build_model.py --data examples/models/CRM-HS/data --component wing --output results/crm_hs/wing_trial` を実行してください。全機生成・受入試験の完了前には旧モデルを置換しません。
