# Codex 月次ハーネス棚卸し

## 目的と境界

この手順は，Codex のハーネス，`AGENTS.md`，repository skill，
`.codex/config.toml`，および関連運用文書を見直すためのものである．#252を継続的な
月次索引とし，判断が確定した各回の月次親Issueをそのsub-issueとして作る．ユーザーが
月次レビューの意思を明示した相談スレッドでだけ実施する．
固定日・定期自動実行・自動Issue作成は行わない．

通常の実装taskはこの文書を読む必要がない．月次棚卸し，モデル更新の提案，または
AGENTS / skill の大きな再編時だけ参照する．

## 入力と読み方

対象期間は前回の確定レビュー以降から棚卸し日までとする．初回だけは，現行状態を
ベースラインとして記録する．

次を根拠として使う．

1. `AGENTS.md`，`.agents/skills/*/SKILL.md`，`.codex/config.toml`，
   `docs/codex/` の正本運用文書．
2. 対象期間のGitHub Issue，PR，Git履歴，CI / review gate と
   `docs/codex-runs/*/review_result.json`．run recordは必ず
   `review_result.json` を先に読み，必要な場合だけ `work_log.md` を読む．
3. 当該repositoryのCodex task一覧と要約．詳細本文は，棚卸しの論点を裏付ける
   必要があるtaskだけに限定する．他projectのtask，私的会話，無関係な会話は読まない．
4. モデル，skills，Codex の運用提案には，その時点の公式OpenAI documentationを使い，
   URL・参照日・根拠要点を当該月次親Issueへ記録する．#252には索引と短い要約だけを残す．

大きなログや生成物は読まない．既存のcompact summary，manifest，Issue / PR記録を優先する．

## 評価表

各観点につき，少なくとも一つの根拠を添えて次の欄を埋める．問題がなければ
「維持」と理由を記録する．

| 観点 | 良かった点 | 悪かった点・兆候 | 根拠 | 推奨action | 優先度 | 想定効果 | 実装対象 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 開発効率 | 着手からPRまでの反復，調査重複，テスト粒度，待機・手戻り |  |  |  | P0--P3 | 時間・反復の削減 | doc / config / skill / code |
| トークン・コンテキスト効率 | 常時指示量，文書読込，skill選択，ツール往復 |  |  |  | P0--P3 | context / 往復の削減 | AGENTS / doc / skill |
| 品質・再現性 | review result，テスト，manifest，PR review，実行証跡の整合 |  |  |  | P0--P3 | 失敗・再解析の削減 | contract / test / workflow |
| 安全性・統制 | 権限境界，cs10操作，破壊的操作，秘密情報，外部変更 |  |  |  | P0--P3 | 安全な自律性 | AGENTS / runbook / workflow |
| 保守性・知識衛生 | 重複，矛盾，古さ，正本の位置 |  |  |  | P0--P3 | 読み違いの削減 | AGENTS / doc / skill |
| 利用者体験・協働 | 進捗，確認依頼，ユーザー実行手順 |  |  |  | P0--P3 | 判断・操作の明確化 | prompt / workflow / runbook |
| モデル適合性 | 過剰制約，完遂性，理由付け，テスト過剰 |  |  |  | P0--P3 | 品質・cost・latency | config / AGENTS / skill |

実トークン数または料金を取得できる場合は記録する．取得不能な場合は，`AGENTS.md` と
読み込んだskillの行数，読んだ文書数，ツール往復数，重複した調査・checkを代理指標とし，
代理指標であることを明記する．推測した数値を記録してはならない．

## AGENTS と skill の判定

`AGENTS.md` には，全taskに必要な不変の安全境界，repository規約，最小のcontext routingだけを
置く．task固有の手順，Phase固有の詳細，長い例，完了済みtaskの履歴は，対象文書または
用途限定skillの正本へ置く．同じ規則は一つの正本だけに置き，他方からリンクする．

各skillは次を確認する．

* descriptionが短く，適用される作業を狭く明示していること．
* root `SKILL.md` が必要最小限のルーターであり，詳細はreferencesやscriptに遅延読込できること．
* 重複・矛盾する指示，または対象期間に再利用実績がないskillがないこと．
* model固有の回避策を，現在のモデルでも必要な根拠なしに保持していないこと．

削除・統合・移動は，実際のtask evidenceと参照検索を確認してから子Issueで実施する．

## 初期設定と以後のモデル変更

2026-09-29 の初期設定では Issue #254 で `gpt-6-sol` と reasoning `medium` に切り替えた。
当時、Solを複雑な coding・agentic workflow 向けとし，`medium` を既定のreasoning effortとした。
一般的なコード作業のモデル選択は当時の公式OpenAI資料
（https://developers.openai.com/api/docs/guides/code-generation，2026-09-29参照）で確認した。
これは初期設定の判断履歴であり、現行の repository 既定値は `.codex/config.toml` を正本とする。

以後に既定モデルまたはreasoning effortを変更する場合は，通常，採択後の独立子Issueで現行設定と
候補を比較する。月次レビュー単体では設定を変更しない。2026-10月の #266 / #268 では，
ユーザー判断により `gpt-6-sol` / `medium` と `gpt-6.1-sol` / `medium` の事前比較を省略した。
これは当該回だけの明示例外であり，移行後の task 成功，手戻り，必要な検証の欠落，所要時間，
取得できる token / credit を次回の月次親Issueで確認する。改善は実測まで主張しない。

2026-12-05 の #277 / #278 では，ユーザーの今回の明示判断により
`gpt-6.1-sol` / `medium` から `gpt-6.2-sol` / `medium` への事前比較を省略する。
#268 の例外の自動延長ではなく，通常の比較規則は以後も適用する。
現行の既定は `.codex/config.toml` とし，通常の開発・文書・Issue操作にはSolを用い，
難しい物理・数値解析・横断判断ではAstraを個別に検討する。一律に高effortやAstraを要求しない。

移行時は構文parse，利用中clientのモデル一覧でのmodel / effort選択可否，短いread-only起動を
確認し，アプリ同梱CLIを含むclient/version・指定model/effort・結果・fallbackの有無を記録する。
旧CLIの非対応だけでモデル全体を非対応と判断しない。起動失敗やfallback時は移行成功とせず，
原因・実model・後続対応を残す。起動確認だけで品質・費用・latency改善を主張しない。

移行後の実績確認の正本は #277 とする。既存の実taskから対象Issue/PR，model/effort，
成功・未完了，手戻り・ユーザー修正，不要な確認停止，必要な検証の欠落，取得可能な
所要時間・token/cache・creditを記録する。未取得は未取得とし，比較専用taskや長時間実行は
追加しない。実績が不足する項目は #277 から次回の月次親へ持ち越す。
#268 では指示短縮の効果を確認できなかった判断を保持し，今回もAGENTS・skillsの大規模な
短縮・移動・統合は行わない。

比較corpusは，対象期間の代表taskから次の4種を選ぶ．各taskは秘密情報を除いた再実行可能な
promptと期待結果を記録する．

1. 小規模な文書・workflow変更．
2. 限定的なコード変更と対象test．
3. Issue / PR 作成・更新を含む運用task．
4. Phase 2のcs10統制を含む，runtimeを開始しない計画task．

各候補を同じcorpusと同じ成功条件で評価し，成功率，手戻り，無用な確認停止，必要な検証の
欠落，ユーザー修正，取得できるtoken / cost / latency，および前節の代理指標を比較する．
重大な安全・再現性の退行がなく，現行より総合的に劣らないことを移行の最低条件とする．
移行子Issueには比較表，更新するconfig・AGENTS・skill，移行後の対象回帰checkを含める．

GPT-6系を候補にする場合は，skillsの短い適用条件とprogressive disclosure，必要な文書だけを
読むrouting，task相応のtesting，明示された完遂条件を特に再評価する．理由なく旧モデル向けの
強い逐次手順や一律test要求を移植しない．

## 月次レビューの記録とIssue化

ユーザーの明示依頼後，調査と提案は直ちに始める。ただし採択・保留・却下をユーザーと
確定するまでは，#252への確定結果コメント，月次親Issue，実装子Issueを作成しない。
確定後，#252のsub-issueとしてその回の月次親Issueを1件作る。月次親を評価・根拠・
採択／保留／却下・進捗の正本とし，#252には月次親への索引と短い要約だけを記録する．

月次親Issueには次を記録する．

* 監査日，対象期間，現行モデルと設定，参照した根拠．
* 評価表，採択・保留・却下の判断，保留の再評価条件．
* 採択した実装子Issueへのリンクと，未採択案を実装しない理由．

採択した改善だけを当該月次親のGitHub sub-issueとして追加する．実装子Issueには目的，変更対象，
受入条件，リスク，必要なexecution target，独立condition数，Mac wall time見積りを記載する．
単なる関連性ではblocking関係を作らない．

#252はOPENのまま維持する。採択事項がない回も月次親に判断を記録し，記録確定後に閉じる。
採択事項がある回は子Issueの完了と実装結果の振り返りを月次親に記録してから閉じる。
次回に持ち越した実測項目は次回の月次親で確認する。
