# Issue #287　2010 diffusive hexのべん毛数別高トルク検証

#263の子Issueとして、#275のhex条件をべん毛数1〜6で比較する。40 msで初期挙動を確認し、2秒の本検証で共通QCとフック応答を比較する。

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

## 40 ms予備検証の結果

cs10予約65は6条件すべて10,000ステップまで完走。有限性と形状は全条件で基準内だった。モータートルク収支残差最大は本数順に0.743、0.362、0.255、0.227、0.211、0.191で、全条件が閾値0.02を超えた。短期の共通QCは0/6 PASS。正の曲げ角剛性の中央値は495.5〜499.6 pN·nm/radで、曲げ項の有効割合は26.2〜60.3%だった。

ローカルの `outputs/2026-12-09/184247/issue287_hex_flagella_count/` に、6軌跡を含む83ファイルの照合記録、共通視点の3D・2Dリプレイ各6本、`pilot_summary.md`、`manifest.json`、`run.log` を保存した。リプレイはすべて41フレームで、6本数で同じ3D表示範囲を使った。 [予備検証のIssue記録](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/287#issuecomment-7547716282)

2秒のcs10予約66は固定コミット `bbf5e87070def97f4cc0bfb9c63f5e978c7325c9` で開始。40 msの最遅条件は6本の1,807秒で、同じ速度なら2秒に約25時間6分かかる。 [本検証の開始記録](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/287#issuecomment-7547686145)

## 2秒の後処理

予約66のaggregateをローカルへ同期し、`conf/phase2_multi_run/2010_diffusive_hex_flagella_count_2s_issue287.yaml` を指定して既存evaluatorを実行する。各本数のリプレイには同じcampaign envelopeと固定視点を使用し、401フレームの3D・2D動画を生成する。

`scripts/03_dataset_building/analyze_issue287_hook_torque.py` に同期済みcampaign、評価summary、#275の2秒参照campaign、#285の実測窓CSVを渡す。集計の主窓は0.5〜2秒。旧3本の同一窓と、立ち上がり0〜40 msの結果も出力する。後方共有長とペア回転には `scripts/03_dataset_building/analyze_issue287_pairs.py --start-s 0.5` を使用する。#275のペア解析モジュールを再利用し、入力SHA-256を保存する。#275の既存2秒軌跡で、F1–F2が後方長1.25 µmを保って各1周する判定を再現した。

同じ保存座標で、べん毛ビーズ中心の菌体ビーズ中心凸包への進入も記録する。診断には全べん毛の保存姿勢を使い、べん毛別の進入フレーム数・最大深さ・時刻を出力する。#275参照の0.5〜2秒で、既存の後方共有長の判定と同時に実行できることを確認した。

## 2秒本検証の結果

予約66は固定コミット `bbf5e87070def97f4cc0bfb9c63f5e978c7325c9` で6条件すべて50万ステップ・2秒まで完走した。条件別の実行時間は約7.4〜29.6時間。同期元・同期先の83ファイルの集合とSHA-256が一致した。数値を全ステップで確認した共通QCは0/6 PASSで、トルク収支残差最大は0.461〜0.743（閾値0.02）。形状QCは1本のみPASSで、2〜6本のべん毛のねじれ角誤差は閾値超過。保存座標の診断では全本数でべん毛ビーズ中心の菌体凸包への進入を検出した。 [cs10完了通知](https://github.com/Kenta-morimori/prj-flagella-estimation/actions/runs/48585191761)

| 本数 | 正の局所角剛性の中央値（pN·nm/rad） | T/K中央値（rad） | 後方共有長1.25 µm以上で遠位部が各1周したペア数 |
| ---: | ---: | ---: | ---: |
| 1 | 476.7 | 0.4195 | — |
| 2 | 496.1 | 0.4031 | 0/1 |
| 3 | 493.7 | 0.4051 | 0/3 |
| 4 | 493.6 | 0.4052 | 2/6 |
| 5 | 493.8 | 0.4050 | 7/10 |
| 6 | 493.7 | 0.4051 | 15/15 |

0.5〜2秒で、実測（半径250 nm）の中央値に対するモデルの T/K は60 nm換算で4.91〜5.11倍、250 nm換算で1.18〜1.23倍、830 nm換算で0.35〜0.37倍だった。3本の T/K は旧seed 0の0.4045 radと今回seed 24の0.4051 radで近い。後方共有長の最大は1.739から1.096 µm、共有区間内に各1周したペアは旧seedのF1–F2から今回0組だった。ペアの達成時刻は異なるため、6本の15/15は同時に全6本が束になったことを示す判定と区別する。

ローカル成果物は `outputs/2026-12-09/191437/issue287_hex_flagella_count_2s/`。MarkdownとA4縦PDFの報告書、全6条件のQC・個別フック統計・ペア診断、401フレームの固定視点3D・2D各6本、`manifest.json` と `synced_campaign_sha256.txt` を保存した。6本数の3D表示範囲の一致、全動画のフレーム数、全7ページのA4縦と内容を確認した。

## トルク掃引の追加検証（提出目標 2026-12-16 JST）

200 pN·nm/本の予約66を再利用し、同じhexの6本数を25・50・100・300 pN·nm/本で追加する。各本数の付着配置、attach seed 0、phase seed 24、参照25 pN·nm/本、刻み4 µsをそろえる。40 ms予備確認と2秒本検証の24条件は、駆動トルクと期間以外の実効設定が予約66と一致する。最大8並列で、本数の多い条件から投入する。QC不合格による自動停止を行わず、30条件すべて50万ステップに到達したことを最終確認する。

予備と本検証の並列設定は `conf/phase2_parallel/hex_flagella_count_torque/`。両ローカルdry-runで24条件、8ワーカー、24の独立出力、初期幾何の一致を確認した。既存の短期結果と新規40 msのQC・固定視点リプレイを確認してから2秒版を開始する。追加2秒版の計算は予約66の実績を用いると約53時間の試算で、共有負荷と駆動トルクによる変動を含む。

#285の報告書に新章を追加する。Fig. 5と6はFig. 3・4に対応し、条件別QCの不合格項目を表にする。Appendix BはFig. 1・2に対応する長さ時系列・角度応答・分布をまとめる。

### 40 ms予備検証と2秒本検証の開始

固定コミット `b9e528acf23a73ec1ac83d14f60388ce86c2f449` の予約67は12月11日13:40 JSTに開始し、14:31 JSTまでに24条件すべてが10,000ステップを完走した。出力は `outputs/2026-12-11/134050/issue287_torque_grid_40ms/`。同期ファイルの集合・SHA-256と、41フレームの固定視点3D・2Dリプレイを各24条件で照合した。有限性・形状のQCは全条件が合格し、共通QCはモータートルク収支により0/24合格だった。結果を診断に用い、QC不合格による停止を設定せずに2秒へ進めた。

同じ固定コミットの予約68を14:34 JSTに開始し、8ワーカーが稼働した。比較の対象は25・50・100・300 pN·nm/本×1〜6本。予備実測からの外挿は約41時間、予約66の実績からは約53時間で、計算完了見込みは12月13日朝〜夜。提出目標は12月16日（水）JST。 [予備確認と本検証の開始](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/287#issuecomment-7611116854)
