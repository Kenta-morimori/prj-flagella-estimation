# Issue #287　2010 diffusive hexのべん毛数別短期検証

#263の子Issueとして、#275のhex条件をべん毛数1〜6で比較する。40 msの短期評価で初期挙動と全条件の共通QCを記録する。

## 固定条件

- 標準2010の `root_torque_segment_couples` と `diffusive`。参照25 pN·nm/本、駆動200 pN·nm/本、フック曲げ係数500 pN·nm。菌体とべん毛の反発はOFF、べん毛間反発はON。Brownianとモーター反転はOFF。
- 中央の六角層に固定配置する。attach seed 0、phase seed 24。4 µs、40 ms、10,000 steps、100 µs間隔の保存軌跡と力・回転の診断。
- 位相seed 0でnf=5・6のべん毛間最小ビーズ中心距離が約0.080 µmだった。seed 24の初期座標を静的に照合した結果、非付着ビーズ間の最小距離は約0.304 µm、異なるべん毛間の最小線分距離は約0.50 µmだった。nf=3も共通の位相seedで対照を取る。
- 共通QCはfinite、body、hook length、flag、motor。hook角は診断値。nf=1では単独回転、nf≥2では同じペアの後方共有長・回転・逆転を記録する。40 msを超える束の維持・周期数は後続検証の判断材料とする。

## 実行計画

実行先は `cs10_user_run`。6条件を `cs10_qualified` の実効6 worker、数値ライブラリ各1 threadで独立に実行する。Mac見積りは#275の別条件の90 step/s換算で各約2分。nf=5・6の実行速度は未計測である。cs10の条件別wall timeと出力先を実績で記録する。

固定commitのcheckoutで、まずdry-runを行い、6条件の設定SHA-256、初期配置、worker数、条件別出力を照合する。

```bash
.venv-cs10/bin/python scripts/01_simulate_swimming/run_parallel.py \
  config=conf/phase2_parallel/hex_flagella_count_diffusive/job.yaml --dry-run
```

予約・開始は[cs10 runbook](../../codex/cs10_runbook.md)の操作別の承認に従う。予約65の実行コミットは `2bce2b6d30c161bc879c13c8476874541570a8bc`。完走後はaggregateのmanifestと6条件のrun summaryを照合する。途中停止の結果には最後の受理時刻・座標とQCを記録する。

キャンペーンと固定コミットのprovenanceをローカルへ同期し、件数とSHA-256を照合する。ローカルの共通evaluatorでQC集計と固定視点replayを作成し、manifestとローカル解析の `run.log` を残す。駆動トルクが比較軸に含まれない条件では、検証済みの条件設定から駆動トルクを取得する。

```bash
uv run python -m sim_swim.analysis.model_development_evaluation \
  --config conf/phase2_multi_run/2010_diffusive_hex_flagella_count_40ms_issue287.yaml \
  --run-dir "$CAMPAIGN_DIR" --output-dir "$EVALUATION_DIR" --render-replay
```

親 #263 に条件別の結果と後続検証の判断材料を共有する。

## 2秒の本検証

ユーザー指定により最終報告の根拠を2秒の6条件とし、40 msの予約65は予備QCとして扱う。2秒版は `conf/phase2_parallel/hex_flagella_count_diffusive/long_duration_job.yaml`。同じ6条件を初期状態から独立に並列実行し、時間を50τ、各500,000ステップに延長する。ローカルの設定照合とdry-runでは、継続時間以外の実効設定、初期配置、実効6 workers、各1 thread、条件別の出力分離が40 ms版と一致した。

最終報告のモデル比較は0.5〜2秒を主窓とする。#285と同じフック角・曲げモーメント・局所角剛性・トルク／剛性・2種類の長さの定義を用い、実測60/250/830 nm換算を併記する。共通QCに加えて、同一ペアの後方共有長と遠位回転を比較する。
