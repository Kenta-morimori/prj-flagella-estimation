# Issue #280 作業記録

- 分類: workflow / no_runtime。独立condition N/A、Mac targeted check概算5–10分。実行範囲は文書・保存記録への机上試適用・軽量check。
- 共有checkout (#275 branch) は読み取りのみ。`/private/tmp/flagella-issue280` にremoteのmainを独立cloneし、mainと同じ `8fd3c95ff0cdb26c3d9b39fe8f1411628c9e9ec4` からDevelopment-linked `codex/issue280-continuation-review` を使用。
- 最初の `gh issue develop` はremote branch作成後、共有checkoutのconfig lock権限で失敗。共有側のbranch切替・ファイル編集なし。独立cloneで既存連携を再確認し、remote branchを明示fetchして使用した。重複branchは作成していない。
- Issue本文・コメント（#280は0件）、親#277の追加コメント、AGENTSとIssue skillを確認。GraphQLでparent #277、Milestone Project & Operations、execution:none、Development branchを照合。roadmap triage labelなし。
- AGENTSへ1原則、既存workflowの「複数仮説の検証計画」「報告と判断ゲート」へ分岐・提示物を追加。skillは導線だけ。運用判断はADR 0033に記録。
- #263のreview_resultを先に読み、固定commitのcompact evidenceを確認。時系列表で終端前の局所診断と予約57終端を分離。予約64相当の後続結果は更新可能コメント由来とし、関連2段落と更新日時・本文hashのみsource_excerpt.jsonに保全。映像未確認・artifact不足を明示。

## Checks とローカルレビュー

- `uv run pytest -q tests/test_codex_completion_reporting_policy.py tests/test_cs10_parallel_policy.py` はuv cacheへの権限制約で起動できず。共有checkoutを変更しないよう既存環境のPythonだけを利用し、次を独立checkoutで実行した。
- `/Users/kentatakemori/Desktop/Research_data_analysis/prj-flagella-estimation-dev/prj-flagella-estimation/.venv/bin/python -m pytest -q tests/test_codex_completion_reporting_policy.py tests/test_cs10_parallel_policy.py`: **6 passed in 0.20s**。conftestが独立checkoutのsrcを優先する。cs10接続・job実行なし。
- 標準Pythonによる変更Markdownのfence/table終端と相対リンク、GitHub固定commitリンクの`git cat-file -e`照合: **PASS、5 files / 14 links**。対象はAGENTS・workflow・skill・ADR・時系列表。
- JSON parse、必須review項目・列挙値・PASSとblocking/next_actionsの整合性、抜粋の元コメントとの一致を確認。schemaはworkflow記載の将来pathに未設置のためschema validator実行とは主張しない。
- `git diff --check`: PASS。
- ローカルセルフレビュー: 受入条件と差分を照合。目的の証拠と診断値、区切り、保留と再検討、Goal中の提示節目、独立作業継続、操作別承認を確認。研究条件・QC・採択閾値・runtimeコードは変更なし。時系列の後知恵、完走=成功、未確認映像の確認済み主張がないことを確認。
- full pytest / simulation / archive再解析 / render / cs10操作: docs/workflow-onlyかつ依頼範囲外のため未実行。Cloud reviewは承認前なので未依頼。mergeは行わない。

## 保全と引継ぎ

共通規則はAGENTS/workflow/skill/ADRとして保持。時系列表・source excerpt・work log・review resultは再現性の証拠として保全。一時的な調査スクリプトはcheckout外の/tmpのみでcommitしない。実行候補・専用設定・新dependencyは追加していない。#278/#279の変更は混ぜない。PRの運用レビュー点は時系列表に明記し、PR作成後に#277へリンクと分岐・レビュー未実施を返す。研究上の判断は#263/#275に残す。
