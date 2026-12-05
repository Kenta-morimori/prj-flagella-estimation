# cs10 Runbook

cs10 は CentOS 7 / glibc 2.17 の CPU 実行環境である。Mac の `pyproject.toml`、`uv.lock`、`.venv` を canonical environment とし、cs10 はこの runbook と `requirements/cs10.txt` に従う `.venv-cs10` を使う。

<a id="cs10-ssh-identity"></a>

## Macからの接続先・ユーザー確認

この利用環境で過去に成功した接続先は **`Ktakemori@cs10`（先頭は大文字K）**。Macのユーザー名 `kentatakemori` とは異なる。#43の予約・portable同期の成功記録を照合し、2026-11-12にも同じ指定で接続して `id -un` が `Ktakemori` を返すことを確認した。[#43の検証記録](../phase2/phase2_263_mk_1tau_result.md)を参照する。他の利用者へこのアカウントを流用せず、その利用者の成功記録で確認する。

接続・同期・引継ぎではユーザー名を省略しない。このMacでは `ssh -G cs10` が `user kentatakemori` を選ぶため、裸の `ssh cs10` を成功例の代わりに使わない。ユーザーの `~/.ssh/config` は自動で書き換えない。

まずMacで、SSHログインを行わずに実効設定を確認する。

```bash
CS10_SSH_TARGET=Ktakemori@cs10
ssh -G "$CS10_SSH_TARGET" | rg '^(user|hostname|port) '
```

この環境の期待値は `user Ktakemori`、`hostname cs10`、`port 22`。`ssh -G` は設定の確認であり、DNS解決や接続成功の証拠ではない。Issue/チャットで接続が許可済みなら、次のread-only確認を行う。

```bash
ssh -o BatchMode=yes -o ConnectTimeout=12 "$CS10_SSH_TARGET" id -un
```

返り値が `Ktakemori` であることを確認してから、許可されたqueue確認・転送等へ進む。当該操作・範囲への既存の明示承認を確認して用い、その範囲内で再承認待ちを作らない。別のユーザー名を推測して認証試行を繰り返さない。`scp`・`rsync`・同期CLIにも同じ明示的なtargetを渡す。

| 観測 | 切り分け・対応 |
| --- | --- |
| `ssh -G` のuserが期待と異なる | 接続指定を修正する。Macの既定ユーザーで認証を試さない |
| `Could not resolve hostname` | 認証に入る前の名前解決エラー。実効HostNameとDNS/VPN到達性を確認する。ユーザー名誤りやVPN切断を、このエラーだけで断定しない |
| timeout / no route | ネットワーク経路・VPN・接続先の到達性を確認する。simulationの失敗とは扱わない |
| `Permission denied` | 実効user・大文字小文字と鍵/agentを確認する。秘密鍵・credentialを記録へ出力しない |
| 接続後の `id -un` が期待と異なる | queue操作・転送を進めず、アカウントを照合する |

引継ぎにはtarget、実効user/hostname、成功時の `id -un`、確認日時、失敗した層を残す。2026-11-12の#44確認失敗では、コマンドは `Ktakemori@cs10` を明示済みで、実際のエラーは名前解決だった。省略時のuser誤りと、このDNS障害を混同しない。

## Setup

以下のSetup・Qualificationはcs10上のshellで行う。ここでのGitHub SSH鍵はcs10からGitHubへアクセスするためのもので、Macからcs10へログインするユーザー指定とは別である。GitHub SSH 鍵を agent へ登録してから、Issue 用 branch を checkout する。

```bash
eval "$(ssh-agent -s)"
ssh-add ~/.ssh/id_ed25519_github_cs10
cd ~/src/prj-flagella-estimation
git pull --ff-only
scripts/cs10/setup_environment.sh
```

setup は uv 管理の `$HOME/.local/bin/python3.11` を使い、source build を禁止して `.venv-cs10` に runtime + pytest を install する。`pyproject.toml` の Mac canonical dependency は install しない。失敗時は package を手動で source build せず、エラー全文と `outputs/.../cs10_setup_probe/` を共有する。

## Qualification

環境を作成後、最初に runtime probe を記録する。

```bash
.venv-cs10/bin/python scripts/cs10/probe_runtime.py \
  --output-dir outputs/2026-08-23/HHMMSS/cs10_runtime_probe
```

続けて fixed workload benchmark を実行する。これは任意 config の並列 launcher ではなく、Issue #209 の worker default を決めるための qualification 専用 runner である。最初に約 10-step の smoke を実行する。

```bash
.venv-cs10/bin/python scripts/cs10/benchmark.py \
  --worker-counts 1 --repetitions 1 --duration-s 0.00004
```

worker default を確認する screen は、次の 251-step 条件を使う。cs10 での実測所要時間は全 12 条件で約 6 分 32 秒（各並列 batch は約 30--36 秒）だった。

```bash
.venv-cs10/bin/python scripts/cs10/benchmark.py \
  --worker-counts 1,2,4,6,8,10 --repetitions 1 --duration-s 0.001
```

通常の短縮 benchmark は `shape_stability_grid.yaml` の 1 条件を、`n_flagella=3`、`duration_s=0.05`（実効 12,501 steps）、`dt_star=1e-4`、固定 seed、state archive 有効で実行する。workers `1,2,4,6,8,10` と、thread 数未設定 / `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` を各 5 回比較する。`--duration-s` で測定時間を明示的に変更できる。manifest には config から算出した `tau_s`、内部刻み `dt_s`、`total_steps` も記録される。

`duration_s=0.05` の full benchmark は cs10 では未実測である。251-step screen の約50倍の積分 step を含むため、短時間の qualification として直接開始せず、長時間 campaign 前の再qualificationとして実行する。

`summary.csv` と `manifest.json` を確認し、全 5 試行成功かつ最大 throughput の setting を候補とする。共有利用のため 2 physical core を留保し、通常 default は最大 8 workers とする。10 workers は上限確認の記録のみである。短縮 benchmark の結果は暫定 default とし、0.5秒以上の長時間 campaign を移す直前に同じ worker 数を再確認する。

## Qualified default (2026-08-23)

cs10 実機では、251-step（`duration_s=0.001`）screen を workers `1,2,4,6,8,10`、各 1 回で実行した。全 job が成功し、`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1` での aggregate throughput は、8 workers で `0.2493 jobs/s`、10 workers で `0.3033 jobs/s` だった。peak RSS は約 55 MiB/job である。

通常 default は共有利用のため **8 workers + thread 数各 1** とする。10 workers は2 physical coreの留保方針に反するため default にしない。screen artifact は cs10 上の `outputs/2026-08-23/174000/cs10_worker_screen/` にある。

## 並列 sweep job（Issue #209）

複数の既存 sweep profile はコピーせず、`conf/phase2_parallel/<job_name>/job.yaml` から参照する。cs10 qualification を使う job には、`execution.max_workers: auto` と `execution.worker_policy: cs10_qualified` を指定する。この policy で`auto`は**実効8 workers**を意味し、`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`を各子 process に設定する。新規の`execution:cs10` parallel jobは、個別の資源制約がない限り`execution.max_workers: auto`を標準とし、過去の固定worker予約・既存jobはその固定commit契約を変更しない。

まず simulation を起動しない dry-run で、worker 数、command、出力 namespace を確認する。

```bash
.venv-cs10/bin/python scripts/01_simulate_swimming/run_parallel.py \
  config=conf/phase2_parallel/example_stage_a_validation/job.yaml \
  dry_run=true
```

実行時は job ごとに `outputs/YYYY-MM-DD/HHMMSS/parallel/<job_name>__<uuid>/` が作られる。`job_manifest.json` の `status`、`failed_configs`、各 config の `exit_code` と `wall_time_s` を確認する。失敗時も他 config は回収されるため、該当 directory の `stderr.log` を確認する。

```bash
.venv-cs10/bin/python scripts/01_simulate_swimming/run_parallel.py \
  config=conf/phase2_parallel/example_stage_a_validation/job.yaml
```

所要時間は選択する profile の条件数・積分時間に依存する。`duration_s=0.5` 以上の長時間 campaign を開始する前には、同じ worker policy で representative workload を再qualificationする。

## compact `generic_multi_run` のheartbeat確認と安全停止

`output.policy: compact` の `generic_multi_run` は、既定で2,500 internal stepsごとに
condition directoryへ`progress.json`、`diagnostic_samples.csv`、`state_archive.partial.npz`、
`trajectory.partial.csv`を原子的に更新する。`progress.json`を先に読み、必要な範囲だけ
`diagnostic_samples.csv`を読む。checkpointのraw sampleは後処理用であり、平均・分位点・window
統計をruntimeのprogress値から採択してはならない。

```bash
COND_DIR=<campaign-root>/<condition-id>
cat "$COND_DIR/progress.json"
tail -n 3 "$COND_DIR/diagnostic_samples.csv"
```

SIGTERMまたはSIGINTでは、runnerは次のinternal step境界で停止する。`run_summary.json`の
`execution.status=partial`、`performance.json`、`campaign_completion.json`、partial archiveを
確認する。このexit codeは130であり、parallel jobではfailed/未aggregateとなる。途中状態から
simulationをresumeしてはならない。

partial evidenceを定性評価する場合は、通常campaignとは別のanalysis directoryを作る。二つの
explicit opt-inが必要であり、出力映像は`PARTIAL`と表示される。dataset採択、profile昇格、
canonical判定には使わない。

partial evidenceは通常の3D+2D replay用であり、hydrodynamics flow overlayには使えない。checkpointは
`hydro_archive.npz`を保存しないため、`--flow-overlay`はpartial manifestを明示的に拒否する。partial
flow replayを必要とするcampaignは、このrunbookの手順を拡張せず別Issueで契約化する。

並列jobに途中停止があり集約済みcampaignが作られない場合は、終端したjobのrootを指定する。
完走条件の軌道と、停止条件の途中軌道・最終受理checkpoint・停止理由を、SHA-256を確認して同期する。
照合後に出力される`transfer.json`には、同期元と各ファイルのSHA-256が入る。

```bash
python scripts/cs10/sync_reference_from_cs10.py \
  --host Ktakemori@cs10 --remote-dir <parallel-job-root> \
  --local-dir <local-job-copy> --layout parallel-job
```

```bash
.venv-cs10/bin/python -m sim_swim.analysis.partial_generic_multi_run \
  --campaign-config <campaign.yaml> --run-dir <campaign-root> \
  --output-dir <analysis-only-partial-input> --include-partial-checkpoint
.venv-cs10/bin/python scripts/03_dataset_building/replay_dataset.py \
  --run-dir <analysis-only-partial-input> --allow-partial \
  --output-dir <partial-replay-output>
```

## 長時間 parallel job の標準運用

Issueの`execution:cs10`は、独立conditionが8以上またはMac見積りwall timeが30分超の
heavy/runtime execution targetとして選ぶ。target未記載・`execution:triage`のIssueでは、
cs10 runtimeを開始しない。

独立conditionが2以上の`execution:cs10` campaignは、`conf/phase2_parallel/<job>/job.yaml`を
必須とする。開始前に`cs10_qualified`（最大8 worker、BLAS thread各1）、conditionごとのoutput
分離、dry-runのcondition→worker→output対応を確認する。launcherが必要なshard modeを未実装である
ことはserial例外にならず、先にparallel対応を実装する。

serial例外は、condition間の技術的依存、排他的資源、またはoutput分離不能をIssue runbookへ具体的に
記録し、そのURLと開始前のUser明示承認IssueコメントURLをIssue Formへ記載した場合だけ許可する。
単に同一campaign manifestへ集約したいこと、または実装都合は例外理由にしない。

Git更新はGitHub SSH agentを持つ**対話**sessionで完了させる。非対話SSHではagentや
`$HOME/.local/bin`が継承されないことがあるため、`git pull`、tmux起動、長時間jobの
開始を一つのSSH one-linerへ混在させない。`tmux`はまず`command -v tmux`、次に
`$HOME/.local/bin/tmux`を確認する。user-local tmuxをビルドする必要がある場合は、
アクセス不能なinclude/lib pathを持つ`C_INCLUDE_PATH`と`LIBRARY_PATH`をunsetしてから行う。

起動・marker・statusは`parallel_tmux.py`を唯一の入口にする。helperはclean worktree、
`.venv-cs10`のruntime import、tmux、`cs10_qualified` policyを検査し、実行前に確定した
output rootとcontrol directoryを記録する。手書きの`RUN_ID`、`JOB_ROOT=$(...)`、`exit`を
含むtmux commandは使わない。

重い simulation artifact の既定出力先は NAS の
`/net/fs01/volume1/work01/Ktakemori/prj-flagella-estimation/outputs/YYYY-MM-DD/HHMMSS/parallel/...`
とする。`Ktakemori`直下はプロジェクト単位で分け、他プロジェクトの出力と混在させない。
`launch.json`、launcher の stdout/stderr、exit marker はリポジトリ内の
`outputs/YYYY-MM-DD/HHMMSS/cs10_parallel/...` に残る。開始前にhelperがNASのプロジェクト
directoryを作成して書込みを検査する。その前に `/net/fs01/volume1/work01` 自体がmountで
あることを検証し、利用できなければローカル側に同名directoryを作らずtmuxを起動せずに
失敗する。NAS容量は各実行前に次で確認する。

```bash
df -h /net/fs01/volume1/work01/Ktakemori/prj-flagella-estimation/outputs
```

```bash
.venv-cs10/bin/python scripts/cs10/parallel_tmux.py start \
  --config conf/phase2_parallel/<job>/job.yaml \
  --session <unique-session> --label <job-label>

.venv-cs10/bin/python scripts/cs10/parallel_tmux.py status \
  --control-dir outputs/YYYY-MM-DD/HHMMSS/cs10_parallel/<job-label>

.venv-cs10/bin/python scripts/cs10/parallel_tmux.py attach \
  --session <unique-session>
```

`status`で job `succeeded`、`failed_configs=[]`、aggregate `completed`、campaignの
`run_summary_count`が期待condition数と一致することを確認する。canonical `conditions/`は
child artifactへのsymlinkであるため、通常の`find`の件数を合否判定に使わない。helperは
Pythonの`Path.is_file()`でsymlinkを辿って数える。`grep "status"`もGit provenanceなどを
混在させるため、合否判定に使わない。

Codexは既定でcs10へ接続・操作しない。接続、queue reservationの作成・取消・pause/resume、
reservationのcommit/config/priority差し替え、dispatcher/tmuxの起動・停止、long jobの開始・停止は、
それぞれについてUserが明示許可した場合だけ行う。CI成功、branch更新、rebase、PR更新、
latest-main反映は、いずれの操作の許可も意味しない。User実行のjobは、command、想定出力、
確認点、最小転送artifactをIssue runbookに記録する。

## モデル開発中の打ち切り判定

Phase 2 の候補を予約する前に、固定commit・入力SHA-256・比較条件ごとに、既知の停止直前からのリプレイと短時間試験の結果を確認する。同じ固定版で棄却が再現した条件を予約する場合は、その実行が次の判断をどう変えるかをIssueに記録する。後続段階は直前の共通QCと固定視点の確認を通過してから予約する。

予約時点で、開始直後に見る保存点、実測速度に基づく次の確認時刻、計算を打ち切る数値条件を記録する。実行中は固定commitと保存ファイルのSHA-256を照合し、用意した判定を保存点に適用する。待機中に固定版の停止が再現した場合も、対象ID・固定commit・再現の根拠を速やかに知らせる。取消を承認された待機予約と実行中予約が連続する場合は、待機側から取り消した後に実行中予約を取り消し、各IDの終端状態と次の開始を照合する。

離散接触の累積仕事を保存する条件で、受動ポテンシャルの基準をそろえて全姿勢で `U(t) ≥ 0`、かつ初期値の上限を確認できた場合は、保存時刻における仕事収支差の下限を検算できる。初期ポテンシャルの上限を引いた散逸と符号付き入力との差を、内部ステップでの絶対入力の累積で割る。入力が小さすぎる保存点は除き、閾値と入力の下限は候補の判定計画で先に定める。

```bash
.venv-cs10/bin/python -m scripts.cs10.check_work_balance <verified-rotation-diagnostics.csv> \
  --expected-sha256 <snapshot-sha256> \
  --initial-potential-upper-j <upper-bound> \
  --minimum-abs-work-j <minimum-input> \
  --maximum-defect-ratio <limit>
```

`threshold_exceeded` は最初に下限が閾値へ達した保存点を示す。`threshold_not_proven` は下限で超過を立証できなかった場合、`insufficient_work` は評価可能な入力に達していない場合である。完走後の共通QCは別途行う。診断コマンドはキューを読み書きせず、取消は予約IDごとの承認に従う。

## Sequential reservation queue

複数branchのparallel jobを予約する場合は、`scripts/cs10/queue.py`を使う。予約時に
branch refをcommit SHAへ固定し、reservationごとのdetached worktreeからforeground launcherを
実行する。予約済みjobは任意shell commandではなく、repository内のparallel-job YAMLだけを
受け付ける。state、event log、reservationごとのstdout/stderrは
`~/.local/state/prj-flagella-estimation/cs10-queue/`、worktreeは
`~/src/prj-flagella-estimation-queue-worktrees/`に保全する。

予約はbranch名ではなくenqueue時点のcommit SHAへ固定される実行契約である。enqueue後に
branchが進んでもreservationを自動で差し替えず、fixed commitとの差異、実行への影響、
「保持・明示許可を得て差し替え・明示許可を得て取消」の選択肢をUserへ提示する。
`enqueue`、`cancel`、`pause`、`resume`、dispatcher/tmuxの起動・停止、既存reservationの
commit/config/priority差し替えは、操作ごとにUserの明示許可が必要である。
一つの指示で対象予約と複数の操作を委任された場合は、その指示で各操作の許可範囲を確認する。

```bash
cd ~/src/prj-flagella-estimation
git fetch origin

.venv-cs10/bin/python scripts/cs10/queue.py enqueue \
  --branch origin/codex/<issue-branch> \
  --config conf/phase2_parallel/<job>/job.yaml \
  --priority 0

tmux new-session -d -s cs10-queue \
  'cd ~/src/prj-flagella-estimation && .venv-cs10/bin/python scripts/cs10/queue.py run'

.venv-cs10/bin/python scripts/cs10/queue.py status
tmux attach -t cs10-queue
```

dispatcherの内部関数名は`dispatch`だが、実際のCLIは`queue.py run`。processの有無を確認するときに`dispatch`だけを検索せず、実argvの`queue.py run`を照合する。tmuxのpane名や`pane_current_command=bash`だけでdispatcher不在と断定しない。既存processを確認したら重複起動しない。

初期版の同時実行数は全体で1である。priorityが高い予約を先に、同じpriorityはFIFOで実行する。
1件だけ実行を許可されたときは `queue.py run --once --only-reservation <reservation-id>` を使う。dispatcherは取得したロック内で待機列の先頭IDを確認し、違う予約が先頭なら起動せずに終了する。
失敗またはmanifest不整合時は全queueをpauseするため、原因を確認してから明示的に再開する。

以下のmutation commandは、対象reservationと操作内容を明示したUser許可を得た後だけ実行する。

```bash
.venv-cs10/bin/python scripts/cs10/queue.py pause
.venv-cs10/bin/python scripts/cs10/queue.py resume
.venv-cs10/bin/python scripts/cs10/queue.py cancel <reservation-id>
```

`cancel`はqueued reservationを即時cancelし、running reservationにはprocess group単位で
停止要求を送る。dispatcher再起動後にrunning processを安全に照合できない場合は`blocked`として
queueをpauseする。通知はcs10からGitHub Actionsを起動し、GitHubアカウントのActions通知を
メールで受け取る。Gmail SMTP、Actions Secrets、通知先のcs10ローカル設定ファイルは使わない。

GitHubの個人設定で **Settings → Notifications → System → Actions → Email** を選び、
Actions通知メールを有効にする。parallel job（queue reservation）の全conditionとaggregateが終端状態に
なった後、`job_completed`を一度だけdispatchする。`state=failed`はActions runを失敗終了（red）させ、
`succeeded`と`cancelled`は成功終了（green）させる。conditionごとの終了やqueue全体が空になったことは
通知しない。

cs10の実行ユーザーは、root権限なしでGitHub CLIを認証する。tokenには対象リポジトリの
`repo`および`workflow`権限が必要である。

```bash
gh auth login --hostname github.com
gh auth status --hostname github.com
```

dispatcherは`gh`が利用不能、またはGitHub認証が無効なら起動を拒否する。成功・失敗・cancelの
reservation終端時だけActions workflowをdispatchし、受理成功はqueue eventへ
`notification_dispatched`、dispatch失敗は`notification_failed`として記録する。予約ごとに通知試行済みを
永続化するため、dispatcher再起動後も自動dispatchは最大1回で、失敗時の自動再試行はしない。
`notification_dispatched`はActions起動の受理であり、workflow完了を保証しない。Actions runの
成功／失敗とGitHub通知メールの受信を確認して、queue eventの通知結果を判定する。

merge前の無害probeとして、cs10でGitHub CLI認証後に既定branchの既存workflowをdry-runする。
この操作はqueueやProjectを更新せず、Actions成功通知がメールへ届くことだけを確認する。

```bash
gh workflow run issue-roadmap-sync.yml \
  --repo Kenta-morimori/prj-flagella-estimation \
  --ref main \
  -f issue_number=219 \
  -f action=edited \
  -f dry_run=true
```

## RPY hydrodynamics archive analysis for generic multi-run

hydrodynamicsを有効にしたgeneric multi-runは、conditionごとのcompact `hydro_archive.npz`（位置・総力）を保存する。解析とrenderは完了済みarchiveのみを読み、追加simulationを開始しない。Issue #225の36条件campaignは、この共通手順を適用した過去referenceである。

レビュー済みの固定commitを予約する前に、既存jobと衝突しないこと、NAS mount・容量、queue/GitHub認証
の短いpreflightを確認する。実行許可を受けたユーザーは次を使う。

```bash
cd ~/src/prj-flagella-estimation
git fetch origin
df -h /net/fs01/volume1/work01/Ktakemori/prj-flagella-estimation/outputs
gh auth status --hostname github.com

.venv-cs10/bin/python scripts/cs10/queue.py enqueue \
  --branch <reviewed-branch> \
  --config <generic-hydrodynamics-job.yaml> \
  --priority 0

tmux new-session -d -s cs10-queue \
  'cd ~/src/prj-flagella-estimation && .venv-cs10/bin/python scripts/cs10/queue.py run'
.venv-cs10/bin/python scripts/cs10/queue.py status
```

成功済みcampaignは、再simulationせず raw archive を含む独立referenceへ整理してから解析する。hydrodynamics動画は任意のmulti-run manifestから、行軸とgroup軸を明示して生成する。世界座標の3D流れ・source contribution・body-fixed断面を表示し、世界座標の軸範囲は動画内で固定する。

```bash
.venv-cs10/bin/python scripts/03_dataset_building/stage_hydrodynamics_reference.py \
  --campaign-dir <parallel-output>/campaign \
  --reference-dir outputs/phase2_multi_run/flagella_count_behavior_v1_r2/reference/2010_project_tau_linked_2s_hydrodynamics_issue225_2026-08-31
.venv-cs10/bin/python scripts/03_dataset_building/replay_dataset.py \
  --run-dir outputs/phase2_multi_run/flagella_count_behavior_v1_r2/reference/2010_project_tau_linked_2s_hydrodynamics_issue225_2026-08-31 --flow-overlay \
  --row-axis phase_seed --group-axis n_flagella --group-axis attach_seed \
  --output-dir outputs/phase2_multi_run/flagella_count_behavior_v1_r2/reference/2010_project_tau_linked_2s_hydrodynamics_issue225_2026-08-31/analysis/hydrodynamics/flow_visualizations
```

QC不通過conditionは該当動画行を`QC failed; visualization omitted`とし、全行不通過groupは動画を作らない。`analysis_manifest.json` に、入力archive provenance、格子密度、単位、QC除外理由、`F_hydro = -F_total`の検証を集約する。条件別静止画・個別動画・sidecar JSONは作らない。

cs10上の成果物は、ユーザーへ完了報告する前にローカルへ同期する。ローカルから次を実行し、cs10のoperational logを除外したうえでSHA-256一致を確認する。

```bash
python scripts/cs10/sync_reference_from_cs10.py \
  --host Ktakemori@cs10 --remote-dir <cs10-reference-dir> \
  --local-dir outputs/phase2_multi_run/.../reference/<reference-name>
```

## Scope and requalification

RTX 3090 は hardware record のみであり、CUDA、PyTorch、GPU benchmark はこの scope に含まれない。OS/glibc、CPython、cs10 requirements、主要 simulation 実装、hardware が変わった場合は setup、probe、benchmark を再実行する。

## Issue #210: serial / parallel qualification

parallel launcher の実 simulation qualification は、同じ clean Git commit と同じ既存 sweep config を使い、次の順で実施する。Mac canonical environment、既存 serial CLI、既存 sweep config、物理解釈は変更しない。比較は bitwise identity を要求しない。

1. Mac で `tests/test_phase2_parallel_job.py`、`tests/test_phase2_sweep_profiles.py`、`tests/test_cs10_qualification.py`、`tests/test_phase2_qualification.py` を実行する。`shape_stability_grid.yaml` と `torque_distribution_grid.yaml` の dry-run で、2010 project profile を確認する。
2. Mac serial と cs10 serial で、各 profile の先頭1 conditionを`duration_s=0.001`へ短縮して実行する。`torque_distribution_grid`には`torque_nm=2.5e-20`も指定し、両 config を251 stepsへ揃える。
3. cs10 で `conf/phase2_parallel/issue210_2010_project/job.yaml` を `run_parallel.py` から実行する。`job_manifest.json` の status が `succeeded`、`failed_configs` が空、全 child の exit code が 0 であることを確認する。
4. 下記比較器を Mac vs cs10 serial の config ごと、および cs10 serial vs parallel job に対して実行する。

```bash
uv run python scripts/01_simulate_swimming/compare_qualification.py \
  --left outputs/.../mac_serial_campaign \
  --right outputs/.../cs10_serial_campaign \
  --output-dir outputs/YYYY-MM-DD/HHMMSS/qualification/mac_vs_cs10_shape_stability

uv run python scripts/01_simulate_swimming/compare_qualification.py \
  --parallel-job-manifest outputs/.../parallel/.../job_manifest.json \
  --serial conf/phase2_sweeps/shape_stability_grid.yaml=outputs/.../cs10_serial_shape_stability \
  --serial conf/phase2_sweeps/torque_distribution_grid.yaml=outputs/.../cs10_serial_torque_distribution \
  --output-dir outputs/YYYY-MM-DD/HHMMSS/qualification/cs10_serial_vs_parallel
```

251 stepsは、#208 の実機 worker screenと同じ最低 execution qualification 条件である。物理的な0.5秒 stabilityやdataset採択の根拠には使わない。比較器は compact な `summary.csv` と`run_manifest.json`、各 condition の`run_summary.json`を読み、Git commit、clean worktree、effective override、expected/completed steps、contiguous step index、finite / shape gate、failure category、主要 stability/residual metric を確認する。数値は `abs(a-b) <= max(1e-9, 1e-6 * max(abs(a), abs(b)))` とする。provenance の不一致または partial failure は数値が近くても FAIL とする。

共有する最小 artifact は、runtime probe の `manifest.json`、各 serial / parallel child の `summary.csv`・`run_manifest.json`・`manifest.json`・各 condition の `run_summary.json`、parallel の `job_manifest.json` である。失敗時だけ対応する `stdout.log`、`stderr.log`、`failure.json`（存在すれば）を追加する。raw `step_summary.csv` と state archive は共有不要である。

serial が失敗した場合は environment / simulation core を先に切り分け、parallel へ進まない。serial が PASS して parallel のみ失敗した場合は child command、output namespace、thread override、stderr を確認する。数値差のみの場合は failure gate と最大差分を report で確認し、根拠なく tolerance を変更しない。

## Issue #232: 18-execution repeat qualification

これは Issue #210 の既存 launcher・worker policy・`compare_qualification.py` を使い、
**実行再現性だけ**を反復 qualification する差分 contract である。#210 の serial command、
parallel start、比較器の個別使用法は再掲しない。物理モデル、dataset、科学 campaign、
comparison tolerance は変更しない。

同じ clean commit で次の matrix を実行する。各 `rep1`--`rep3` は別の出力 root に保存し、
既存出力を上書きしない。

| environment | profile | repeats | effective condition |
| --- | --- | --- | --- |
| Mac serial | `shape_stability_grid` | 3 | `baseline` |
| Mac serial | `torque_distribution_grid` | 3 | `segment_couples_diffusive_fp3_ft1p5` |
| cs10 serial | 同上 | 3 | 同上 |
| cs10 parallel | 両 profile を同一 job で実行 | 3 | 同上 |

すべて `duration_s=0.001`（251 steps）とし、Issue #210 の固定 config / seed をそのまま使う。
各 `repN` では Mac serial vs cs10 serial を profile ごとに2本、cs10 serial vs parallel を1本
比較する。各 profile・comparison の3反復がすべて PASS のときだけ集約 PASS とする。partial
failure は数値が近くても FAIL とし、比較器の既定 tolerance（`atol=1e-9`, `rtol=1e-6`）は変更しない。

cs10 から同期するのは `run_manifest.json`、`summary.csv`、各 condition の
`run_summary.json`、parallel root の `job_manifest.json` だけである。cs10 operational log、
tmux log、credential、raw `step_summary.csv`、state archive は同期しない。同期後、artifact count、
SHA-256、各 `run_summary.json` の execution / finite / shape / failure QC record を検査する。

結果証跡は `docs/codex-runs/20260905_031600_issue232_qualification/` に固定する。
