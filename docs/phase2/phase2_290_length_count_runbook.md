# Issue #290 べん毛軸長と本数の比較検証

[Issue #290](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/290) の条件・特徴量・出力要件に従う。先行比較は `nf=1〜6`、軸長2.5b・5.0b・7.5b、seed 24の18条件である。#289の実効設定を基準とし、16ビーズの初期配置を末端側で切り詰めて6・11ビーズの条件を生成する。駆動200 pN·nm/本、基準25 pN·nm、物理刻み4 µs、保存間隔0.1 msを共通にする。輪郭長は2.9b・5.8b・8.7b。

## 初期条件と再利用

初期配置と旧軌跡は `sim_swim.analysis.flagella_length_count` で監査する。#289の旧10条件を元の `development_evaluation` 契約で確認し、基準25 pN·nmの6条件を比較対象にする。旧実行の固定commit、元manifest、archiveと回転診断のSHA-256、実効設定と初期座標を照合する。新規12条件と旧6条件の実行manifestは独立に保ち、後処理で結合する。

2026-12-19 JST のMac監査では18条件の初期座標を確認した。6・11ビーズの座標は16ビーズのprefixと一致し、軸方向投影長は2.500104b、5.000209b、7.500313b。初期の菌体中心凸包内のべん毛ビーズは全条件0個、菌体–べん毛中心間最小距離は0.218 µm。#289の7.5b・seed 24・基準25 pN·nmの6軌跡は、実効設定、初期座標（誤差最大7.89×10⁻¹⁵ µm）、SHA-256、完走状態を照合し、再利用候補として監査済み。局所平均・回転・共有長の解析精度は後処理と短時間スクリーンで確認する。

## cs10 実行

| 段階 | 設定 | 条件数 | 観測時間 |
| --- | --- | ---: | ---: |
| 短時間スクリーン | `conf/phase2_parallel/hex_flagella_length_count/screen_job.yaml` | 12 | 40 ms (10,000 steps) |
| 本検証 | `conf/phase2_parallel/hex_flagella_length_count/job.yaml` | 12 | 2 s (500,000 steps) |

両jobは `cs10_qualified`、`max_workers: auto`（実効8）、数値ライブラリ各1 thread、個別出力、`geometry_all_conditions` preflightを用いる。Macでdry-runを照合し、同じ固定commitをcs10にfetchした後にcs10のdry-runで条件とworker planを確認する。`scripts/cs10/queue.py` で固定commitに予約し、実行中の状態と成果物を確認する。短期スクリーンの汎用QC、初期形状・回転の確認と固定視点replayをユーザーとレビューしてから本検証を確定する。2026-12-19 JST にユーザーが本IssueのVPN接続・予約を含むcs10操作を許可した。各予約のcommit・YAML SHA-256・予約ID・出力先を記録する。

QCは両段階とも `diagnostic_only` とし、トルク残差、形状変形・接触等を診断として記録する。数値例外、実行失敗、未完走、欠損は区別する。
