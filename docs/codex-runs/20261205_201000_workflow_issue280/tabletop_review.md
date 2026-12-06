# Issue #280: #263 保存記録への机上試適用

対象は [#280](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/280)、月次親は [#277](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/277)。これは改定した運用を過去の判断点へ当てはめた机上確認であり、当時この運用が実施されたという記録ではない。新 simulation・archive 再解析・render は行っていない。映像そのものは今回確認していない。

目的の証拠は「同じ2本の後方共有区間と滑らかな回転が同じ時間窓に持続すること」。品質制約は既存の全3本の共通 QC 等、診断値は完走時間、力の振れ、前進量等とする。以下の長さ・角度・時間・相殺率は保存記録の比較値であり、新しい採択閾値ではない。成功例の採択と #263/#275 の物理開発完了は本 task の対象外である。

## 時系列と分岐

日時は記録名と固定 commit による JST の順序。run directory の時刻は個々の結果の取得時刻を保証しない。追記された Issue コメントは段落の記載順でのみ整理し、コメントの作成時刻を後続追記の取得時刻に使わない。特に予約57の**鎖別局所診断は終端評価より先**であり、両者を一つの時点へまとめない。

| 判断点・その時点で分かっていた証拠 | QC・診断値 | 新手順での分岐 | 提示物・見る箇所 | 未確定の判断／後から判明した事実 |
| --- | --- | --- | --- | --- |
| 12/4、終端取得前の部分束と鎖別局所診断 [S1]。80 nm の slot 0・2が近接しても、0.72/0.95/1.10 sから各2 msの固定4 µs再生でslot 0遠位位相の93.5–99.3%が往復で相殺。 | 1.2 sまでの部分束集計と局所座標の一致。近接と正味回転は別。2 s全体の共通QCはこの記録では未取得。 | 最初の代表結果として方向確認。滑らかさは未判定、近接だけを根拠にした同系列の延長は保留。原因調査は合意済み短時間範囲内で分離する。 | S1の `late_guard80_pair_motion` と `artifacts`。同じslot 0・2の全鎖／遠位部を同じ窓で比較し、往復と正味回転を見る。 | 一周期全体の滑らかさ・緩和後の持続は未確認。後の終端QC 0/3をこの時点の既知事項にしない。 |
| 12/4、局所的な駆動配分の比較 [S2]。80 nm、0.95 sのslot 0根元の振れが同じトルクの5点配分で約294→5.25周/秒。 | 力の分解・30局所窓は原因調査。初期状態からの束と形状は未検証。 | 手段変更の方向確認。局所診断改善だけで長時間へ進まず、初期状態の短期比較で何を判断するかと区切りを記録する。 | S2の `direct_force_analysis`、`motor_support_screen`、artifact一覧。対照と変更の同一姿勢・同一トルク・同一窓で根元と遠位部を併記。 | 配分変更による長時間の目的改善は未判定。後の起動時QC停止や320 msの束切れをこの時点へ持ち込まない。 |
| 12/4、40 ms立ち上げの320 ms延長 [S3]。slot 2・4の1.25 µm以上の同一ペアは0–235.2 msまで。slot 4遠位部の相殺が220 msの7.9%→234 msの95.6%。 | 320 msまで共通QC合格。局所2/1 µsでも相殺が残る。6/7点支持で力の振れ低下は局所診断。 | QC合格と目的の持続が食い違う節目で同系列の追加延長を保留。基準例・回転評価・支持の手段を再検討して提示。 | S3の `evidence.json` とreviewのartifact参照。赤・緑の組の235 ms付近の離脱、220/234 msの遠位回転を同じ視点・速度で比較。 | 緩和後の安定候補は未確定。6/7点の初期状態からの物理判定や予約57終端は後続。 |
| 12/4 22時台、予約57終端の照合 [S4]。3条件が2 s・各500,000ステップ完走。S1の局所往復もこの時点では既知。 | 長時間共通QC合格0/3。保存姿勢からの補正が初回曲げ時刻を越えても短時間比較に限る。 | 完走を成功にしない。同型の曲げ失敗と目的未確認を併記し、同系列の長時間追加を保留して再検討。 | S4の `artifacts.fixed_camera`、`common_qc_summary`、`same_pair_sensitivity`、`first_failure_replays`。2 sの全体像とS1の鎖別局所窓を区別して提示。 | 後日の予約64相当の横向き化は未取得。終端を局所窓だけで代表させない。 |
| 12/5、予約64に先立つ早期中央補強の局所比較 [S5]。0°で元の548 ms停止を越え620 msまで、±5°は580 msまで後方共有区間が残る。 | その局所窓は共通QC合格、交差・対象2本の遠位逆回転0件。初期姿勢から860 msと緩和後の複数周期は未検証。 | 方針変更時の比較提示。許可済み局所screenの結果を支持材料としつつ、2 sへの移行・採択は必要な方向判断まで保留。 | S5の `phase0_matched_local_comparison`、`phase0_earlier_middle_bend_extension`、`phase0_terminal.fixed_camera_replay`。540–620 msの同じペア・視点と曲げを対照と併記。 | 691 msでの同型停止、860 msの横向き化はこの固定記録にはない。短期の改善から後半の成功を推測しない。 |
| S5後のコメント追記 [S6]。予約64相当の局所延長は0°691 ms、±5°743/748 msで同じ根元曲げに到達。さらに674 msから第3曲げ係数0.085の0°は860 msまでQC合格だが、828.4 msで後方共有長0、860 msで束軸85.29°、幅内共有長2.688 µm。 | QCを保っても後方の目的が失われる。別の係数戻し案も後方共有長0。コメントは固定視点での確認を報告する。 | 同型失敗の時点で補強・延長系列を保留し、後方束喪失の判明時に基準例・手段を再検討。既存予約の停止・cancelはこの判断から指示しない。 | S6の該当段落と、必要な比較窓674–860 ms、特に828.4/860 msを指定。slot 2・4の後方軸、幅内共有長と後方共有長を分けた比較が必要。 | 正確な追記・取得時刻と直接のartifact/manifest参照はこのコメントだけでは不足。本 task では映像未確認。新しい2 s候補・滑らかな後方束の採択は未判定。 |

## 根拠と artifact の所在

各固定記録は `review_result.json` を先に読み、続いて compact `evidence.json` の関連項目を確認した。local PASS は記録・診断作業の完了を意味し、研究上の採択を意味しない。

- S1: [review_result](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/50fddddaf3a06db3bd3b8798af691678ddc298a6/docs/codex-runs/20261204_163252_phase2_issue263_pair_smoothness/review_result.json) / [evidence](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/50fddddaf3a06db3bd3b8798af691678ddc298a6/docs/codex-runs/20261204_163252_phase2_issue263_pair_smoothness/evidence.json)。`artifacts` に局所図・鎖別JSONとSHA-256がある。
- S2: [review_result](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/6f30bcf1cd4d5c3651ae3443b07f4c25d5f08f8e/docs/codex-runs/20261204_163859_phase2_issue263_motor_oscillation/review_result.json) / [evidence](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/6f30bcf1cd4d5c3651ae3443b07f4c25d5f08f8e/docs/codex-runs/20261204_163859_phase2_issue263_motor_oscillation/evidence.json)。
- S3: [review_result](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/696cbefbbff9444ff9a5d8372ce0c70a92583e27/docs/codex-runs/20261204_171100_phase2_issue263_startup40_pair_320ms/review_result.json) / [evidence](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/696cbefbbff9444ff9a5d8372ce0c70a92583e27/docs/codex-runs/20261204_171100_phase2_issue263_startup40_pair_320ms/evidence.json)。
- S4: [review_result](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/0a39f16cc00d81d33e57e1f21f0cd6df40f5996d/docs/codex-runs/20261204_221551_phase2_issue263_q57_terminal/review_result.json) / [evidence](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/0a39f16cc00d81d33e57e1f21f0cd6df40f5996d/docs/codex-runs/20261204_221551_phase2_issue263_q57_terminal/evidence.json)。固定視点3Dの記録先は `outputs/2026-12-04/111512/issue263_reservation56_repair/q57_3_221551_terminal/qc_eval/replay/nf03/grid_swim3d.mp4`、記録SHA-256は `f914a19079caee6e6f1914092142eb901f0e2fa8921c9981da3e750c09bdd806`。
- S5: [review_result](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/51e0fea2f6a47a5f6d299689f4f63212c72eaef9/docs/codex-runs/20261205_173000_phase2_issue263_earlier_middle_bend/review_result.json) / [evidence](https://github.com/Kenta-morimori/prj-flagella-estimation/blob/51e0fea2f6a47a5f6d299689f4f63212c72eaef9/docs/codex-runs/20261205_173000_phase2_issue263_earlier_middle_bend/evidence.json)。
- S6: [#263 コメント「予約63の終端と予約64の再判定」以降](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263#issuecomment-7434448442)。2026-12-05 JST参照。更新可能なコメントで、作成後の追記を含む。固定記録 S5 と区別する。参照時点の関連2段落・更新日時・本文hashは [source_excerpt.json](source_excerpt.json) に保存した。

出力先とhashは保存記録からの引用であり、今回のcheckoutでは実ファイルの存在・デコード・hashを再検証していない。S1–S5にも対照と変更を同条件で並べた映像一式が揃うかは未確認。S6には直接artifact参照が不足する。研究上の方向確認には、成功例（未確保ならその明示）・紛らわしい例と各代表結果を、同じ菌体固定視点、範囲、速度、slot色で並べ、全鎖／遠位の位相と後方共有区間を併記する必要がある。ここでは不足と判断点を記録し、再解析・renderを追加して埋めない。

## PR で確認してほしい点

- AGENTS は短い共通原則に留まり、分岐と提示物の正本が既存workflow節にあるか。
- 目的の証拠・QC・診断値が区別され、局所改善からの続行が無制限にならないか。
- S1/S2/S3/S5で方向確認し、S4/S6で保留・再検討する整理に納得できるか。後知恵や映像確認済みの主張が混入していないか。
- 合意済みscreenと独立作業を継続でき、定型作業ごとの無用な確認停止を増やさないか。

文書PRの運用レビュー結果は月次親 #277へ記録する。研究上の未判定事項は #263/#275に残り、この表だけで採択しない。
