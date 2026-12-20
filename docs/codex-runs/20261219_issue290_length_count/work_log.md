# Issue #290 の作業記録

## 2026-12-19 JST

- ユーザーと検証条件・特徴量・出力要件を確定し、Issue本文を更新。seed 24を先行し、第2 seedは比較結果のレビュー後に判断する。QCは `diagnostic_only`。VPN・cs10予約操作はユーザー承認済み。
- 16ビーズの基準初期構造から6/11ビーズを作る処理、短時間・本検証の並列job、再利用監査を実装。#289の7.5b条件6件の実効設定・初期座標・元archiveのSHA-256を照合。
- 短時間スクリーン（固定commit `84b4f38cb5822e1912b12bf36beaba1f87b95e51`、予約71）は17:56開始、18:34終了。新規12件を完走し、18条件の比較、回転精度確認、401保存時刻からの短期replayを用いてユーザーレビューを実施。
- ユーザーの長時間本検証からmerge直前まで進める指示を受け、予約72（固定commit `fa16e7f4a252664c3c8e7fa4ad1e164fe745dffb`）を18:45開始。Mac/cs10 dry-runで12独立条件、実効8 workers、各library 1 thread、geometry preflight、config hashを照合。初回予測12月20日20:40 JSTをIssueへ記載。

## 2026-12-20〜21 JST

- 予約72を監視し、予測時刻と中間進捗をIssueへ記録。12月21日00:17:20 JSTに全12件×500,000ステップ完走（実測29.53時間、failed configs 0）。161ファイルを標準同期して集合・SHA-256を照合。
- #289の長尺6条件との共通比較18件、特徴量・QC・時系列を作成。18条件×20,001保存時刻、108条件窓行、378べん毛行、630ペア行、QC18行、比較manifestの45ファイルを検証。内部回転累積phaseの利用不能区間、共通有効時間、形状逸脱の回数と時刻を明示する集計を追加。
- 3×6・同一時刻・固定視点・共通スケール、菌体軸と平均べん毛軸を表示した全2秒のoverview（401フレーム、5 ms時刻間隔）と回転観察用replay（2,001フレーム、1 ms時刻間隔）を生成。両MP4の全フレームデコードと初期・中間・最終フレームの表示を確認した。
- 成果物 `outputs/2026-12-19/184534/issue290_validation/` に `validation_review.md`、両replay、比較CSV・NPZ・図表、汎用評価、元archive、`deliverables_verification.json`、239成果物のSHA-256 manifestを保存。結果の要点と第2 seedの選択肢をIssueおよびチャットで提示済み。
- 全pytest 1,057件PASS（197.30秒）、light 391件PASS。ユーザー判断を待って最終成果物・レビュー記録、PR・Cloud reviewとrequired checksを確定する。
