# Phase 2 `run_summary.json` contract

## Purpose

`run_summary.json` is the compact, formal first-read artifact for one Phase 2 simulation or campaign condition. It aggregates existing diagnostics and does not change the physical model, gate definitions, thresholds, or `step_summary.csv`.

Issue #186 の `output.policy: compact` では、全内部 step の診断・strict QC をオンライン集約する一方、全step CSV は書かない。`all_step_metrics` は各数値列の min/max/final/finite、gate は first failure の時刻・category・target を持つ。compact archive は物理時間一様で、標準 `output.archive_interval_s: 0.001`（0.5 s なら約501 state）である。これは 25--1000 fps replay、約100 Hz 回転の1周期約10点、`dt_star` 間の同じ物理時間解像度を両立するためである。archive より高い fps は補間せず拒否する。未定義の将来の全step指標は compact archive だけから完全再構成できないため、必要時は短時間 debug policy を使う。

## compact heartbeat と partial evidence

`generic_multi_run` が compact condition を実行すると、既定で
`output.checkpoint_interval_steps: 2500` ごと（および終端時）に次を同じ
condition directoryへ原子的に更新する。これは resume 用stateではなく、停止・例外時にも
定量・定性診断に残す評価証跡である。

- `progress.json`: status、completed/total internal steps、`t_star`、`t_s`、wall time、steps/s、online QC extrema、first failure。
- `diagnostic_samples.csv`: checkpoint境界のraw diagnostic/body diagnostic行（各列は`diagnostic_` / `body_`接頭辞で衝突なく保存）。平均・標準偏差・分位点・移動窓・任意の`tau`範囲は、ここから後処理で計算する。onlineの平均値を正本にしてはならない。
- `state_archive.partial.npz` と `trajectory.partial.csv`: checkpoint時点までのreplay入力。最終の`state_archive.npz` / `trajectory.csv`とは区別する。

SIGTERM/SIGINTは次のinternal step境界で安全停止し、`run_summary.json`の
`execution.status=partial`、`performance.json`、conditionのpartial evidence、campaignの
`campaign_completion.json`を残してexit code 130で終了する。この状態では`summary.csv`と
`run_manifest.json`を作らず、parallel aggregateも生成しない。正常完了時は既存final artifact
contractを維持し、`progress.json.status=completed`へ確定する。debug policyは全step CSV互換を
維持し、heartbeat artifactを追加しない。

partial evidenceをreplayするには、先に
`python -m sim_swim.analysis.partial_generic_multi_run --include-partial-checkpoint`で
analysis-only inputを作り、さらにreplay側で`--allow-partial`を明示する。映像には`PARTIAL`を
記録し、dataset採択、profile昇格、canonical判定の入力に使用しない。

partial evidenceは通常の3D+2D replayだけを対象とする。hydrodynamics flow archiveは正常完了時だけ
`hydro_archive.npz`として保存し、checkpointでは保存しない。そのため`--flow-overlay` / hydrodynamics
replayはpartial manifestを明示的に拒否する。partial flow replayが必要になった場合は、保存量・QC・
provenanceを別Issueで設計する。

## モーター反作用の方向別診断

segment-couple 駆動では、各べん毛の第1ビーズを共通原点として、駆動トルクと菌体反作用の
合計を同じ力評価時刻で求める。`motor_reaction_axial_residual_ratio_max` と
`motor_reaction_transverse_residual_ratio_max` は、それぞれ当該べん毛軸への射影の絶対値と
軸直交成分のノルムを設定駆動トルクの絶対値で割った、べん毛間の最大値である。
駆動トルク自体の設定値からのずれは `motor_drive_axial_error_ratio_max`、
計算不能な軸や力対は `motor_degenerate_axis_count` で確認する。
方向別残差を計算できないステップでは、全ステップ集約の `finite` が false になる。
共通の開発評価では、QCに `max_motor_reaction_axial_residual_ratio` を指定すると
軸方向のみをトルク合否に使う。全ベクトルで判定する既存キャンペーンは
`max_motor_torque_balance_residual_ratio` を指定する。横方向残差はどちらでも診断に残る。

## ねじれ角の診断扱い

開発評価の `qc.exclude_diagnostics_from_gate` に `flag_torsion_err_max_deg` を
指定した場合は、ねじれ角の上限超過を合否判定から外す。測定値は実行要約と評価表に
残り、有限性およびほかの形状・モーターの判定には従来の条件を使う。

共通開発評価の `qc.mode: diagnostic_only` は全診断・超過の記録を保持し、
閾値による合否を付けない。完了した軌跡の評価表とリプレイには診断扱いを明記する。
実際の計算例外、未完走、出力の不足は実行上の失敗として扱う。

## 固定ステップの先頭区間

compact run で `output.qc_prefix_steps` に正の整数を指定すると、そのステップを受理して
菌体とべん毛の診断を集約した時点で `run_summary_prefix.json` を原子的に保存する。
指定値は総ステップ数より小さくする。同ファイルの `window` はゼロ始まりの半開ステップ区間
と物理時刻を持つ。`all_step_metrics`、`extrema`、`gates` はこの区間だけの値で、
その後の実行で上書きしない。実行全体の完了判定には `run_summary.json` を使う。
長時間の共通開発評価は、先頭区間の結果を `prefix_window_qc.csv` に出力し、
`window_qc.csv` の全実行区間の結果と区別する。

## Location and reading order

- Single simulation: `<run>/sim/run_summary.json`
- Sweep / multi-run: `<campaign>/<condition>/run_summary.json`

Read `manifest.json` and `run_summary.json` first. Inspect raw diagnostics only through the bounded CLI below; do not load a complete `step_summary.csv` into Codex context during routine analysis.

```bash
uv run python scripts/03_dataset_building/inspect_run.py \
  --run-dir outputs/.../condition_001 \
  --gate shape_nonbody --episode 1 \
  --columns t_s,shape_pass_nonbody,first_fail_category_nonbody,hook_len_rel_err_max
```

The CLI requires a time window or a `gate`/`episode`, requires 1--12 columns, and returns at most 1,000 rows (100 by default).

## Schema version 1.0

Machine-readable top-level validation contract: `schemas/phase2_run_summary.schema.json`.

- `execution`: `completed`, `partial`, or `unknown`. `unknown` means an older output lacks enough manifest time metadata; it does not mean pass or fail.
- `sampling`: observed temporal spacing and the episode policy. Durations are physical seconds but are bounded by observed samples; they do not claim an unobserved threshold-crossing time.
- `gates.finite` and `gates.shape_nonbody`: existing per-step gate values, without reinterpretation.
- `gates.shape_body`: `available` only when body diagnostics exist. Missing diagnostics are `unavailable`, never treated as a body failure or pass.
- `episodes`: maximal consecutive observed fail samples. `start_t_s` / `end_t_s` are the first / last observed fail times; `next_observed_pass_t_s` records recovery when observed. `observed_duration_s` is therefore a sampled span, not an unobserved threshold-crossing duration. `persistent_observed` means at least three consecutive observations, not a new physical acceptance threshold.
- `extrema`: selected existing diagnostic maxima and their observed times.

Each gate stores at most 32 episodes. When that limit is exceeded, it retains early, late, and long episodes and records the omitted count. No per-step time series is copied into JSON. The generated file is capped at 64 KiB; generation fails rather than silently emitting an unbounded artifact.

## Generation and compatibility

New simulations generate the file automatically after their diagnostics are written. Existing outputs can be summarized without re-simulation:

```bash
uv run python scripts/03_dataset_building/analyze_dataset.py --analysis-kind run-summary \
  --input-dir outputs/.../condition_001
```

The command does not modify source diagnostics. Replacing an existing summary requires `--overwrite`.
