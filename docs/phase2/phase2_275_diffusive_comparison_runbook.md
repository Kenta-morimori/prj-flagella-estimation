# Issue #275: 標準2010 diffusiveの非hex／hex比較

親Issue #263へ返す診断比較。120 ms（3τ）のshort screenを確認し、長期は
**2秒（50τ）**とする。canonical採択、部分束の最低長・持続率の閾値、トルク増加は扱わない。
この設定PRだけでは #275を閉じない。

## 条件とprovenance

| 条件ID | 菌体 | 初期配置 | screen / long |
|---|---|---|---|
| `nonhex_as000_ps000` | 三角断面、15 beads | seeded_surface、as000/ps000 | 30,000 / 500,000 steps |
| `hex_slots024_ps000` | 六角断面、30 beads | explicit_center_layer_slots、[0,2,4]、ps000 | 30,000 / 500,000 steps |

両条件とも3本、標準`root_torque_segment_couples`＋`diffusive`、駆動・参照トルク
各2.5e-20 N·m、τ=40 ms、dt_star=1e-4（4 µs）。菌体–べん毛反発OFF、
べん毛間反発ON、Brownian・モーター反転OFF。#255の反作用補正、初期hook調整、
トルク立ち上げ、根元support変更は導入しない。座標と回転診断は100 µs間隔で保存する。
保存点間の位相差だけから刻み内の逆回転がないと断定しない。

既存launcherの1 campaign・複数condition構成を使う。source configは
`conf/sim_swim_2010_hex.yaml`（pending）で、`model_profile`は変更不可のsource provenanceとして
両条件に残る。Aはこのprofileから菌体断面と付着指定だけを変更した対照であり、
profileの公称30 body beadsをAの実粒子数と解釈しない。実際の15/30 beadsと付着点は
condition overrides・geometry preflightで確認する。Aの実効設定は標準
`conf/sim_swim_2010.yaml`に共通の出力・時間・反発設定を適用したものとテストで照合する。
両条件の付着点と初期べん毛座標は丸め誤差内で一致し、根元間距離は約0.866 µm。

## 実行前確認

execution targetは`cs10_user_run`、独立2条件。Macは設定照合と短時間チェックのみ。
別条件の90 step/s換算では120 msが約6分／条件、2秒が約93分／条件。
cs10所要時間は実測で更新する。

以下のdry-runはsimulationを起動しない。固定commitのclean checkoutで実施し、
commit SHA、job・campaign・base configのSHA-256とplanを保存する。

```bash
.venv/bin/python scripts/01_simulate_swimming/run_parallel.py \
  config=conf/phase2_parallel/issue263_2010_diffusive_baseline/job.yaml --dry-run
.venv/bin/python scripts/01_simulate_swimming/run_parallel.py \
  config=conf/phase2_parallel/issue263_2010_diffusive_baseline/long_duration_job.yaml --dry-run
```

`cs10_qualified`、実効2 workers、数値ライブラリthread各1、2つの出力先、中央層の
非hex slots 0/1/2・hex slots 0/2/4を確認する。時間は3τ／50τで指定し、浮動小数点の
ceilにより1 step増えることを避ける。物理時間は120 ms／2秒に丸め誤差内で一致する。

cs10接続、enqueue、reservation置換、cancel、pause/resume、dispatcher/tmuxとjobの
開始・停止には各操作の明示承認が必要。dry-run成功やPR更新を実行許可と解釈しない。
運用コマンドは`docs/codex/cs10_runbook.md`を使い、短期と長期を自動連続予約しない。
2秒は初期状態からの独立runとし、途中保存点からのresumeは前提にしない。

## QCと長期への移行

120 msを回収したら、まず`run_summary.json`とmanifestを読む。finite、body、hook length、
flag、motorを既存contractで判定する。hook angleは診断値。motor force / torque残差の
閾値は各1e-8 / 0.02を保持する。形状と数値計算が健全で、short-screen QCと固定視点
3D replayをreviewした条件だけ2秒へ進める。片方が不健全なら、2条件の長期jobをそのまま
開始せず、対象を再確認する。

motor残差だけが基準外でもFAILをPASSに変更しない。形状・数値の健全性を別記し、
ユーザーの実行承認後にdiagnostic-onlyとして観察を続ける。dataset・採択根拠にはしない。
数値停止や形状破綻時は原因、最後の受理stepと時刻、checkpoint、途中軌道を保存する。
このPRは新しい自動停止ロジックやQC閾値を追加しない。

完走campaignは既存evaluatorで集計する。`STAGE_CONFIG`は短期なら
`conf/phase2_multi_run/2010_diffusive_nonhex_hex_012s_issue275.yaml`、長期なら
`conf/phase2_multi_run/2010_diffusive_nonhex_hex_2s_issue275.yaml`。
`CAMPAIGN_DIR`はparallel出力内のaggregate `campaign`、`EVALUATION_DIR`は該当run内の出力先。

```bash
.venv/bin/python -m sim_swim.analysis.model_development_evaluation \
  --config "$STAGE_CONFIG" --run-dir "$CAMPAIGN_DIR" \
  --output-dir "$EVALUATION_DIR" --render-replay
```

これは既存archiveの後処理であり再simulationしない。未完走条件を完走入力として渡さない。
partial replayはcs10 runbookのpartial evidence export手順を使い、completed QCと区別する。
非hexを含むcampaignでは六角専用のslot map・初期配置図を省略する。
共通QC heatmapと固定視点replayは両条件を保持し、従来の全hex campaignでは専用図も保持する。

## 結果共有（3D replay必須）

共通evaluatorのheatmap・manifest・固定視点replayに加え、保存済みcampaignから次の
比較動画を作る。`REPLAY_DIR`は該当run内の比較動画用出力先。

```bash
.venv/bin/python -m sim_swim.analysis.phase2_replay \
  --config "$STAGE_CONFIG" --input-dir "$CAMPAIGN_DIR" \
  --camera-envelope-input-dir "$CAMPAIGN_DIR" --output-dir "$REPLAY_DIR" \
  --mode render-only --view 3d --camera-3d fixed \
  --view-range-mode campaign-envelope --fps-out-3d 25 \
  --condition-id nonhex_as000_ps000 --condition-id hex_slots024_ps000 \
  --max-panels-per-grid 2 --overwrite
```

A/Bを同じカメラ・範囲・再生速度・鎖色で並べたMP4を共有する。共通時刻の100 µs保存点を
選び、異なる時刻を同じ時刻として並べない。途中停止では停止時刻を明記した途中動画も添える。
疎な動画で滑らかに見えることだけを回転の証拠にしない。

比較表には次を併記する。既存の共通診断を使い、Issue専用evaluatorは追加しない。
mainに未統合の診断機能が必要なら、採択済み共通機能の取り込みを別途確認する。

- 全3本の共通QCとmotor残差、数値停止・形状破綻・最終受理時刻。
- 同じ2本の識別、後方共有区間の長さ・菌体側／遠位側の位置・持続時間。
- 明示した緩和後の窓での全鎖／遠位部の位相・正味回転数・角速度・逆回転・相対位相。
  両方が各1周したかを示し、観測不足は判定保留とする。保存間隔で解像できない振動は
  固定4 µsの局所再生による確認事項として残す。
- 菌体内部への進入と、定義した菌体前方軸に対する符号付き前進量。

outputはJSTの`outputs/YYYY-MM-DD/HHMMSS/`配下に置き、`run.log`・manifestを残す。
cs10後処理後はMP4、比較表、QC summary、manifest、必要な再解析archiveをローカルへ同期し、
相対path・件数・SHA-256を双方で照合する。operational log・credentialは同期しない。
ローカル再生確認後、親#263に比較表と再生可能なMP4参照を返す。
設定PRでは結果を先取りせず、実比較・replay・同期は未実行と明記する。

新規ADRは不要。物理モデル・公開API・採択方針を変更せず、本runbookと設定を実行条件の正本とする。
