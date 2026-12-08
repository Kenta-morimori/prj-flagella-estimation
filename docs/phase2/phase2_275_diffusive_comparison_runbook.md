# Issue #275: 標準2010 diffusiveの非hex／hex比較

親Issue #263へ返す診断比較。120 ms（3τ）のshort screenを確認し、長期は
**2秒（50τ）**とする。基準比較に加えて下記の駆動トルク比較を扱う。
部分束の採択閾値とcanonical採択は親 #263 で扱い、ロール減速の原因調査は #284 に渡す。
#275の受入範囲は診断比較、QCの記録、結果と再解析データの共有までとする。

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
この基準比較はcommit `826198a` で完走し、固定視点replayと結果を
[親#263](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263#issuecomment-7448320776)
へ共有済み。駆動トルク比較の実施経緯と確定結果を以下に記録する。

## 駆動トルクの段階比較の経緯

各べん毛の駆動を2・4・8・12倍（5.0e-20、1.0e-19、2.0e-19、3.0e-19 N·m）とする。
参照トルクは2.5e-20 N·m、剛性・反発・初期条件は基準と同じ。参照トルクとの不一致を
この比較だけに明示して許可する。2秒の本比較では4 µs、各500,000 stepsを維持し、
1倍は上記の完走結果を使う。回転数が増えても、形状または同一ペアの部分束が維持される
とは限らないため、遠位回転数・ロール・接触・共有長を別々に記録する。

`conf/phase2_parallel/issue275_diffusive_torque/` のjobを使う。
実効worker数、入力SHA-256、初期配置、condition別出力は固定commitのdry-runで確認する。

| job | 時間・刻み | condition |
|---|---|---|
| `job.yaml` | 40 ms・4 µs | 両形状 × 2、4、8、12倍 |
| `step_check_job.yaml` | 40 ms・2 µs | 同じ8条件の刻み対照。必要な条件に絞る場合は開始前にjobを固定する |
| `long_duration_job.yaml` | 2秒・4 µs | 初回候補。両形状 × 4、12倍 |
| `long_duration_remaining_job.yaml` | 2秒・4 µs | 後続候補。両形状 × 2、8倍 |
| `long_duration_4x_job.yaml` | 2秒・4 µs | 4倍の単独batch。非hex・hexの2条件 |

40 msは起動時の形状・数値健全性を見る。4 µsと2 µsで形状や回転の傾向が変わる候補は、
刻みの切り分けができるまで長期に進めない。短期QCと固定視点replayを確認し、4・12倍の
いずれかが不適なら、そのまま長期jobを開始せず、両形状で比較可能な倍率とそのjobを確定する。
短期確認を通った最高倍率を優先し、前段の結果から次の倍率を決める。形状が保たれる境界は
単調と仮定せず、最大の**検証済み**倍率と実測した不健全条件を併記する。

40 msの両刻みで12倍に菌体凸包への進入が見られたため、2・8倍を先行し、
短期で進入が見られなかった4倍を独立したbatchで検証した。この先行batchでの12倍の検証は40 msまでとした。

各batchを共通evaluatorに渡す際は、固定済みjobの `conditions` を
`--condition-id <ID>` で1件ずつ指定する。複数batchを一緒に集計するときは
`--run-dir` を繰り返し、入力batchに含まれるIDを過不足なく指定する。
形状・有限性、モータートルク残差、数値停止は分けて報告する。残差FAILは維持する。

### 10・12倍向けに準備した比較

| job | 時間・刻み | condition |
|---|---|---|
| `high_torque_short_screen_job.yaml` | 40 ms・4 µsと2 µs | 10倍（2.5e-19 N·m）、非hex・hexの計4条件 |
| `high_torque_2s_job.yaml` | 2秒・4 µs | 10・12倍（2.5e-19、3.0e-19 N·m）、非hex・hexの計4条件 |

これらは実行候補として準備したjob。最終的な12倍・4 µsの2秒比較は次節のjobで実行した。
10倍・4 µsの2秒比較は実行していない。

短期の12倍は、参照トルク・配置・刻みが一致する4 µsと2 µsの既存結果を使う。
10倍の短期では両刻みの有限性、根元付近と全鎖の形状、菌体凸包への進入、回転位相を照合する。
2秒では8倍を比較対象として、0.5秒以降に同じ2本が後方共有長を保って各1周できる窓と
逆方向の位相変化を同じ固定視点replayで確認する。全積分ステップの形状QCと保存座標での
上限超過の頻度・持続を併記し、横トルクは目視の形状判定から外す。既存の共通QC値も記録する。

10倍の短期QCとreplay確認後に2秒へ進む。進入や局所変形のある条件は診断として記録する。
`dt_star=1e-3`（40 µs）は #203 と対応づける粗刻み対照の候補。刻みによる変化を調べる場合はまず
40 msで比較する。12倍より高い駆動は10・12倍の結果から追加するか判断する。

### 4／40 µsの2秒診断

ユーザー指定により、このbatchは40 µsのshort screenを挟まず、`coarse_torque_2s_job.yaml` の
全条件を最初から2秒の診断として実行した。基準の参照トルクとτ=40 msを使った。

| 積分刻み | 駆動 | 非hex・hexの合計 | 各条件のステップ数 |
|---|---|---:|---:|
| 4 µs | 12倍 | 2条件 | 500,000 |
| 40 µs | 1・4・8・10・12倍 | 10条件 | 50,000 |

実効8 workersで4 µsの2条件から投入し、空いた枠で残りの条件を進める。目的の比較は、同じ
倍率での菌体ロール、緩和後に同じ2本が後方共有長を保つ時間・各1周・逆回転、および形状の
持続を揃えた固定視点で見ること。有限性・形状・モーター残差は既存QCを記録し、進入と
局所誤差は診断として併記する。数値計算が途中停止した条件は最終受理時刻と保存座標を
回収し、比較可能な共通時刻と各条件の全保存区間を再生する。完走条件の採択は別途判断する。

### 2秒比較の確定結果と成果物

固定参照トルク2.5e-20 N·m、τ=40 msで、非hex・hexをそれぞれ10条件、計20条件で比較した。
全条件が2秒に到達し、有限性の超過と途中停止はなかった。

| 積分刻み | 駆動 | 非hex・hexの合計 | 固定コミット | 両形状の形状QCが基準内の倍率 |
|---|---|---:|---|---|
| 4 µs | 1・2・4・8・12倍 | 10 | 1倍 `826198a`、2・8倍 `5d4564f`、4倍 `b3b057b`、12倍 `d330d72` | 1・2倍 |
| 40 µs | 1・4・8・10・12倍 | 10 | `d330d72` | 1倍 |

- 全20条件でモータートルク残差が閾値0.02を超え、共通QCはFAIL。40 µsの4倍以上は菌体形状の超過が各50,000ステップの約99%以上で続き、ロールと部分束の定量比較から外した。
- 4 µsの8倍（F1・F2）と12倍（F0・F2）は、0.5秒以降に後方共有長1.25 µm以上を保ち、両形状で同じ2本の遠位部が各1周した。代表窓の保存点間では遠位部の逆回転を検出しなかった。全鎖では8倍非hexのF1と12倍hexのF2に、それぞれ約0.00163周と約0.00032周の逆方向変化があった。形状QCは両倍率で超過があり、12倍hexでは該当窓のF0の根元側ビーズ中心が菌体凸包に最大約0.33 µm進入した。
- ローカルの `outputs/00_issue275_torque_dt/README.md` から、固定視点MP4 `replay_dt4us.mp4` と `replay_dt40us.mp4`、全条件の `condition_comparison.csv`、`manifest.json`、位相・接触・形状診断を参照できる。各MP4は上段hex、下段非hexで、各パネルの表示範囲は再生中固定。25 fpsで実時間2秒を9.64秒に再生する。元の `state_archive.npz` と `run_summary.json` は比較表から辿れる。
- [基準1倍の結果（#263）](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263#issuecomment-7448320776)、[4 µsの2・4・8倍（#263）](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263#issuecomment-7469990973)、[40 µsと4 µsの12倍の結果（#263）](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263#issuecomment-7499088801)を共有済み。実測トルクとhook曲げ剛性の照合、および倍率の採用判断は後続で扱う。

### ロール減速調査への引継ぎ（#284）

- 座標と回転位相を100 µs間隔で保存する。保存軌道から長軸周りの符号付きロールと
  長軸の向き、全鎖・遠位部の回転を追う。べん毛間最小離隔、接触の持続、後方共有長、
  菌体内部への進入を、同じ鎖の識別とともに記録する。
- 記録した走行では `force_window_diagnostics.csv` とそのmanifestを回収する。基準1倍・4 µsはこの機能の導入前。100 µs区間の
  菌体長軸まわりの駆動・ばね・曲げ・ねじり・hook・反発・合計のトルク、モーター残差、
  べん毛間の近接・反発診断を、各区間の平均・最小・最大・有効step数として残す。
  ここでのトルクは菌体beadsへの直接作用。流体結合を含む角速度の寄与とは区別する。
- 基準の0.6秒台とhexの0.95秒付近に加え、各軌道で実際に現れた低ロールの前・中・後と、
  近い回転位相の対照を選ぶ。比較表には時刻、condition ID、保存点と力の区間を対応させる。
  100 µsより短い事象と因果の確認は後続 #284 に渡す。
- 固定視点3D replay、比較表、力の時系列、再解析用の座標archiveを照合し、#284へ参照を渡した。
  [4 µsの1〜8倍の引継ぎ](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/284#issuecomment-7469990690)と[追加の刻み・高トルク対照の引継ぎ](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/284#issuecomment-7499089311)を参照。

新規ADRは不要。物理モデル・公開API・採択方針を変更せず、本runbookと設定を実行条件の正本とする。
