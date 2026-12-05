# Issue #275 設定PR作業記録

- 対象: #275 / 親 #263。execution:cs10、cs10_user_run、独立2条件。
- base: origin/main 8fd3c95。branch: codex/issue275-diffusive-comparison。
- Issue Developmentのlinked branchを `gh issue develop` で作成・一覧確認。
- Issue本文を120 ms screen・2秒長期・比較3D replay共有へ更新。Issueはopenのまま。
- campaignはhex source profileのprovenanceを保持する。Aの実効設定を標準projectと比較し、
  body 15/30 beads、初期付着点一致、べん毛座標差4.24e-22 m、根元距離0.8660254 µmを確認。
- 時間を3τ/50τとして30,000/500,000 stepsを確認。物理時間は120 ms/2秒と丸め誤差内で一致。
- 両jobのdry-runで実効2 workers、thread各1、独立出力、入力SHA-256を確認。
  詳細はpreflight_evidence.json、ローカルplanはoutputs/2026-12-05/192035/issue275_preflight/。
- 共通evaluatorの六角専用図が非hexで失敗することをコードレビューで発見。
  source overridesから断面を確認し、混合断面では専用図だけを省略する。
  従来のhex図、共通QC、3D replay、motor FAIL判定は保持する。legacy manifestにgeometryを要求しない。
- Mac smokeは各80 µsのみ。有限座標とrotation_diagnostics.csvの生成を確認。
- cs10接続・予約・実行、120 ms/2秒campaign、実軌道のrender・同期・親Issueへの結果投稿は未実施。
  新規閾値・物理モデル・公開API変更なし。ADR不要。

## 検証

- 設定/並列関連: 71 passed（新規test 3件の段階を含む）。
- 新規最終testと共通evaluator regression: 33 passed。最初のgeometry必須判定でlegacy fixture 3件が失敗し、検証済みconfig overridesを使う判定に修正して全件PASS。
- Ruff、YAML/JSON parse、diff --checkを実施。
- commit hookの初回light test収集は既存outputs内の調査testのImportErrorで停止。
  outputsを除外したlight testsは375 passed / 640 deselected。hookを無効化せず同じ除外でcommitする。
- full pytestは設定中心の限定変更のため省略。実campaign/replayの結果はまだ存在しない。

## 最終セルフレビュー・引継ぎ

- 一時調査コード: repository内へ追加なし。
- 実行候補: 2 campaignと2 jobを#275へ引継ぎ。採択・新規予約の許可は含まない。
- 共通機能: 六角専用図の適用判定だけを調整。Issue ID・slot・時刻への依存なし。
- 再現性証拠: preflight_evidence.jsonとreview_result.jsonを保全。
- 実比較後に同じペアの部分束・位相・角速度・逆回転・進入・符号付き前進量と固定視点MP4を共有。
- short-screen QC/replay review後の2秒実行、Cloud review、mergeは未承認・未実施。
