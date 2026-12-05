# Issue #278 作業記録

- 2026-12-05 JST。source #278、月次親 #277、継続索引 #252。
- `no_runtime` / `execution:none`、condition / heavy Mac wall timeはN/A。軽量check見積り5〜15分。
- 共有#275 checkoutは読取のみ。default `main` (`8fd3c95`) からDevelopment連携branch
  `codex/issue278-gpt62-sol-medium` を作り、`/private/tmp/flagella-issue278` にremote cloneした。
  最初の `gh issue develop` は共有checkoutの.git/config書込で失敗したが、remote branch・連携は作成済み。
  `gh issue develop --list 278` で確認し、そのbranchを独立checkoutへ取得した。
- `.codex/config.toml` のmodelだけ変更。medium、sandbox、approval、networkはmainと同一。
- 月次手順に今回限りの比較省略、通常Sol / 難しい判断でAstraの個別検討、#277の実績確認を追記。
  #254/#268の履歴とADR 0029は保持。AGENTS・skillsの大規模整理は対象外。
- 起動証拠は `startup_check.json`。app同梱CLI 0.169.1でmodel/mediumの掲載と2回の短い起動を確認。
  未信頼の独立checkoutなのでmodel/effortは明示指定。永続trustは変更していない。
- 既存共有checkoutの .venv の実行ファイルを読み取り利用した。対象test 6件、ruff、script lifecycle、
  TOML/JSON parse、参照検索、diff checkを実施。依存追加・full pytest・simulation・cs10操作は未実施。
  docs/config中心のためfull pytestは不要。新しいtestやIssue専用scriptは追加していない。
- local self-reviewで#278受入条件と差分を照合。config以外の現行説明は月次手順のみが該当。
  実行記録は再現性証拠として保持。品質・費用・latencyの改善は未評価。
- CI / codex-review-gateはPR後のmerge gate。Cloud reviewは未依頼、mergeは行わない。
  #277へPR・検証・未取得指標を引き継ぐ。#252はPR時点とmain反映済みを区別して表示する。
