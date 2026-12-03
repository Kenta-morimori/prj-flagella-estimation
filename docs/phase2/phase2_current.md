# Phase 2 Current

このファイルは，Phase 2作業を開始するときに読む短い現在地ドキュメントである．
現在のbaseline，Active work，Next queue，blocker，優先参照先のみを記載する．
採択判断と過去結果は`phase2_tasks.md`，詳細仕様はconfig・test・task-specific doc・ADRを参照する．

## Goal

Phase 2は，3D物理simulation modelを構築し，数値・物理妥当性と長時間安定性を検証して，
Phase 3が使用するcanonical physical simulation modelをfreezeする．
2D投影，擬似顕微鏡化，clip生成，べん毛本数の識別可能性評価はPhase 3の責務である．

## Current baseline

- 標準simulation profile: `conf/sim_swim_2010.yaml`
- 2010 project profile: supported baseline
- 2015 project model: dataset候補には不採用（#184、2026-09-23）。profileは診断用に保持し、supported昇格はしない。2015 paper profileの採否は別判断
- Phase 3 handoff: freeze済みcanonical modelのsimulation archive，provenance，physical QC
- `n_flagella=4`: diagnostic-only
- `n_flagella>=5`: canonical training scope外
- training candidate: 全時間strict passを要求
- CLI例: `KEY=VALUE`形式を第一表記とする
- 新規runの時間scale: `reference_torque`（`tau_s=eta*b^3/|T|`）。過去再現は`legacy_fixed_tau_s_1`を明示する
- compact `generic_multi_run`: 2,500 internal stepsごとにheartbeat / partial evidenceを原子的に保存する（#186）。これはresumeや採択根拠ではない
- parameter・閾値・dataset条件: config，test，registryを正本とする

採択判断は`docs/phase2/phase2_tasks.md`のDecision Indexから確認する．

## Active work

### Issue #263　後方束を維持する遊泳候補

データ生成候補は参照τを0.04秒に固定し、通常刻みを `10^-4 τ`（4 µs）とする。最初は根元3点・20 nm補正の0°で、駆動トルクだけを変えた3条件を40 msずつ比較する。軸トルク、共通QCと全系の合力・合トルク、時間窓ごとの仕事収支、3本の束、回転、実測計算時間を照合する。横トルクは短い力腕での急増と接触・仕事・束の変化を時刻で比較する。細かい刻みはその局所再計算に使い、予約53は既存の束の比較対照に残す。4 µsの短期結果で候補を絞り、2秒などの長期検証へ進めて複数周期と±5°を確認する。[データ生成刻みでの初回比較](phase2_263_g1_pivot_screen.md#データ生成刻みでの比較)

固定4 µsの3条件は各40 msを完走し、共通QCに合格した。各1,001保存姿勢で束が成立したが、駆動トルク0.65、1.00、1.35倍の最大1 ms仕事収支差は順に30.0%、33.3%、45.6%だった。最小束長は2.541、2.771、3.075 µm、Mac実測は265、292、326秒。最も遅い鎖の回転量をそろえても0.65倍の束が最も短く、トルク低下で長期に進める根拠は得られていない。細刻みで異常区間を調べ、4 µsで再検証する。[固定4 µsの40 ms結果](phase2_263_g1_pivot_screen.md#固定4-µsの40-ms結果)

基準トルクの5–6 msを同じ保存状態から1 µsで再計算すると、仕事収支差は33.3%から0.0462%に下がった。4 µsでは差の約71%が5.680–5.720 msに集中し、第3鎖の付着ばねと隣接する菌体ばねで伸びが制限値を超えた。最大横トルクの5.884 msはこの窓より後だった。最初の超過直前の5.704 msからは、2 µsと1 µsの診断で伸び制限を発動せず、同じ16 µsの収支差は0.667%、0.167%だった。通常刻み4 µsでばねの過伸長を抑える数値更新を、この保存点から検証する。[時間窓、ばねの伸び、同一状態での刻み比較](../codex-runs/20261203_103300_phase2_issue263_generation_dt_screen/evidence.json)

ばねの伸びが制限に近づいたときに軸方向の剛性を接触積分へ加える候補を実装した。固定4 µsの5–6 msを同じ状態から再計算すると、伸び制限への到達は3回から0回、仕事収支差は33.3%から0.168%になった。3トルクの40 ms比較で、効果が初期姿勢からも再現するか、実際の計算時間とあわせて測る。[固定4 µsでのばね剛性の試験](phase2_263_g1_pivot_screen.md#固定4-µsへのばね剛性の組み込み)

剛性を加えた0.65倍と1.00倍は各40 msを完走した。最大1 ms仕事収支差は0.194%、0.169%、最小束長は2.542、2.772 µmだった。1.35倍は接触の仕事整合性チェックで2.608 msまで受理して停止した。停止直前の状態から、既存の高精度計算で同じ4 µsのステップを通過できた。失敗した最初の計算から高精度計算へ移るようにし、1.35倍を初期姿勢から再度確認する。[40 msの結果と接触の再計算](../codex-runs/20261203_105200_phase2_issue263_spring_tangent_contact_retry/evidence.json)

1.35倍は精密な再計算を有効にして40 msを完走した。共通QCと全1,001姿勢の幾何基準を満たし、最小束長は3.074 µm。4–5 msの仕事収支差は13.8%だった。次の候補は、1 msの収支差0.169%と束長の余裕を確認した1.00倍を優先する。固定4 µsの0.12秒比較を開始し、最初の40 msで短期試験の仕事・材料位相を再現した。95–96、112–113 msと後半の束を確認する。[1.35倍の再試験と1.00倍の延長](../codex-runs/20261203_110200_phase2_issue263_torque_retest/evidence.json)

旧配置の予約47は仕事収支の差が大きく、長時間候補から外した。予約48～50の固定版で局所的に再現した接触計算の停止は、同じ停止直前座標からステップ内接触解法で通過した。正式予約の実行状況はIssue #263で追跡する。[元配置の停止点](phase2_263_g1_pivot_screen.md#予約48の結果を読む時間窓)・[予約と選定状況](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263)

ステップ内接触解法、D駆動、根元ねじりなしをそろえて初期配置を比較すると、40 msまでに元配置は0.772 nm後退し、第2鎖を同軸にした配置は0.945 nm前進した。両配置で束幅は上限0.286543 µmを超えた。同軸配置の−5°・0°・+5°では、36–40 msに正味前進したのは−5°だけで、3位相とも40 msまでに束幅は回復しなかった。元配置では根元ねじりを残す条件も40 msで後退し、束幅は上限を超えた。[同軸配置と初期位相の比較](phase2_263_g1_coaxial_slot2.md)・[元配置の根元ねじり比較](phase2_263_g1_pivot_screen.md)

予約51の同軸3位相と予約52の元配置2条件では、共通QC・固定視点再生の後、0–40、40–80、80–120 msで3本が菌体後方に共有する連続区間を比較する。暫定基準は長さ2.5 µm以上、幅0.286543 µm以下、相互軸角20°以下、後方軸角15°以下。初期緩和後に3本それぞれの完全回転を1周以上観測し、評価時間の90%以上で束条件を満たすことを目安とする。周期が足りなければ保留し、観測長を見積もる。定常性は複数周期と初期位相摂動で確認する。符号付き前進は推進診断として記録する。非hexの2010 project対照にも同じ指標を適用し、12月11日を目安に推奨候補または選定保留の根拠を報告する。[最新の判定方針](https://github.com/Kenta-morimori/prj-flagella-estimation/issues/263)

予約51・52で0.12秒を完走した3条件は共通QCを通過した。40–80、80–120 msの暫定後方束条件の成立時間は各0%。連続束の中央値は後半窓で約1.50 µmに短縮し、0.12秒で各鎖は0.48～0.54周だった。途中停止した2条件は停止時点までを評価した。[予約51・52の結果](phase2_263_g1_pivot_screen.md#予約52の012秒結果と次の検証)

予約53の根元3点は0.12秒を完走し、共通QCに合格した。後半2窓とも幾何基準の成立時間は100%で、束長中央値は2.607、2.860 µm。最も遅い鎖は0.610周で周期判定は保留。80–120 msの仕事収支差は絶対モーター入力の15.8%で、公称軸トルクに対する横成分が一時167倍になった。対照は103.172 msで接触解法の細分化上限に達した。1秒は保留し、軸トルクに限定した局所駆動と接触更新を短い再生で検証する。[予約53の判断](phase2_263_g1_pivot_screen.md#予約53の判定と次の検証)

軸トルクのみの根元4点は8 msで束長1.366 µmに縮んだ。根元3点を維持して力腕で重み付けすると、2 µsの局所計算で32 msまで幾何基準を保ち、最後の束長は2.520 µm、最も遅い鎖は0.199周だった。24–32 msの仕事収支差は0.0252%。開きは遅くなったが菌体側端の後退が続き、束長の余裕は約20 nmになった。予約54で2 µsと1 µsを40 msまで比較する。[局所比較](phase2_263_g1_pivot_screen.md#予約53の判定と次の検証)

同じ初期姿勢・ソルバーで根元の曲げ剛性を0.10から0.05に下げると、約0.198周で束が0.594 µm長くなり、差はほぼ全て菌体側に現れた。菌体側の幅が上限を超え始める時刻は16.92 msから27.84 msに遅れた。0.05は40 msまで共通QCと保存姿勢の幾何基準を満たし、終点の束長は2.818 µm、最遅鎖は0.246周だった。0.05を優先し、1 µsでの再現性と完全回転を通した束維持を確かめる。予約54の0.10の2刻み比較は既存の固定版で行う。[同一ソルバーでの比較](phase2_263_g1_pivot_screen.md#剛性010と005を同じソルバーで比較)

0.05の1 µs刻みは6.346 msの次のステップで同時刻の接触切替が繰り返された。既存の検証付き分割をこの場合にも試すと、停止直前の状態から共通QCを保って40 msまで進んだ。2 µsと1 µsの40 msの束長は2.818 µmと2.840 µmで、両刻みとも菌体側の開きは約28 msから続いた。最遅鎖は約0.25周で、開きの回復と完全回転の判定が残る。[剛性0.05の2刻み比較](phase2_263_g1_pivot_screen.md#剛性005の1-µsと2-µsの40-ms比較)

0.05の2 µs刻みでは、56 msで束長が暫定基準の2.5 µmを下回り、共通QCに合格した80 msでも2.277 µmだった。40–80 msの短縮の約93%は菌体側端の後退に由来した。1 µsでも64 msの束長は2.428 µmで、菌体側からの短縮が再現した。最遅鎖は80 msで0.460周。0.12秒までの回復を確認し、完全回転と緩和後の判定は保留する。[40–80 msの保存軌道と刻み比較](phase2_263_g1_pivot_screen.md#剛性005の4080-msでの束の開き)

剛性0.05の根元3点は共通QCを保って120 msに達し、80–120 msの幾何成立時間は0%、終点の束長は1.933 µmだった。最遅鎖は0.616周で、1秒への移行を保留する。80 msの同じ状態でトルクをべん毛の線分へ分散すると、束長は最大2.859 µmまで回復し、88 msでは2.589 µmに縮んだ。次は同じ初期姿勢から分散方式を比較し、回復が過渡応答かを確かめる。[120 msと駆動位置の比較](phase2_263_g1_pivot_screen.md#120-msまでの再生と駆動位置の比較)

同じ初期姿勢から線分分散を使うと、7.44 msで束長が2.5 µmを下回り、32 msで1.087 µmだった。共通QCには合格し、同じ約0.198周の比較でも根元3点の3.115 µmに対して1.158 µmだった。分散の長時間移行は保留し、ねじりの伝達係数を抑えた短期比較で初期の開きを切り分ける。[初期姿勢からの線分分散](phase2_263_g1_pivot_screen.md#初期姿勢からの線分分散)

分散の伝達係数20 s⁻¹は2 µsで12 msまで暫定の束長を保った。同じ11 ms保存状態から1 µsで再生した12 msの束長は2.439 µmだった。旧根元3点の短い力腕を10 nmで補正すると、旧軌道の95–96、112–113 msでの仕事収支差は0.064%、0.157%になった。初期姿勢からは7.860 msで接触解除に止まり、修正した通常のソルバーで停止直後の2 µsを受理した。6–7 msは1 µsで仕事収支差0.079%と束長3.335 µmを確認した。次は1 µsで初期姿勢からの軌道と計算時間を照合する。[分散の刻み感度と短い力腕の補正](phase2_263_g1_pivot_screen.md#旧根元3点の短い力腕を抑える比較)

10 nm補正の1 µs再生は初期姿勢から12 msまで共通QCに合格し、束長3.327 µm、全区間の仕事収支差0.298%だった。最遅鎖は0.068周で、さらに長い確認が必要。接触計算が長引く際に分割を先に試すようにし、既知の停止点の1ステップは同じ終点座標と散逸で約208秒から約1.8秒に短縮した。[早期の分割と12 msの軌道](phase2_263_g1_pivot_screen.md#接触計算が長引く場合の分割)

通常設定の10 nm補正を固定1 µsで32 msまで進め、共通QCと801姿勢の暫定幾何基準を満たした。終点の束長は2.970 µm、仕事収支差は0–32 msで0.110%、最遅鎖は0.173周。菌体側の幅は22.80 msから上限を超えている。0.12秒の計画では、同じ1 µsで力腕重み付けと比較する。2条件の初期離隔・並列計画・保存先を確認した。[通常設定と並列計画](phase2_263_g1_pivot_screen.md#通常の設定での10-nm補正と012秒の並列計画)

10 nm補正は固定1 µsで80 msまで共通QCに合格し、40–80 msの幾何基準の成立時間は100%だった。束長は57.56 msの2.627 µmから80 msの2.791 µmまで回復した。菌体側の幅は上限を超え続けたが、基準内の区間の菌体側端は約0.17 µm戻った。最遅鎖は0.421周で、周期に基づく判定は保留。次は同じ1 µsの0.12秒比較で、80–120 msにも回復が続くかと仕事収支を確認する。[80 msまでの3本の束・鎖間距離・相対位相](phase2_263_g1_pivot_screen.md#10-nm補正での最初の束長の回復)

10 nm補正の80–100 msも共通QCと幾何基準を満たし、100 msの束長は3.071 µmだった。旧候補で異常が出た95–96 msの仕事収支差は0.0323%。98.36 msの同じ姿勢では補正により横トルクが公称軸トルクの30.74倍から8.88倍に下がった。最遅鎖は0.522周で、周期判定は保留。0.12秒の比較に向けて、8 msからの保存点と仕事収支の早期確認手順を準備した。[100 msの窓別診断と仕事収支の監視](phase2_263_g1_pivot_screen.md#9596-msの仕事収支と100-msまでの束)

10 nm補正の単一条件を120 msまで進め、共通QCに合格した。40–80、80–120 msとも幾何基準の成立時間は100%。100.84 msから遠位側の幅が上限を超え、束長は120 msで2.875 µmだった。旧候補で異常が出た112–113 msの仕事収支差は0.0336%。最遅鎖は0.627周で、周期判定は保留。固定1 µsの0°・−5°・+5°は各240 µsの初期離隔・共通QCに合格した。[0.12秒の両窓と位相摂動の起動](phase2_263_g1_pivot_screen.md#112113-msの仕事収支と012秒の局所軌道)

固定1 µsの−5°・+5°は、高速化後のMac並列実行で各32 msを約13分で完走し、共通QCに合格した。0°を含む3条件とも801保存姿勢で幾何基準を満たした。菌体側の幅は−5°、0°、+5°の順に20.92、22.80、24.04 msで上限を超え、最小束長は2.848、2.969、3.045 µmだった。32 msの最遅鎖は各約0.173周。次の0.12秒の同刻み比較に向けて、10 nm補正と力腕重み付けの並列計画を再確認した。[位相摂動後の32 msの束](phase2_263_g1_pivot_screen.md#位相摂動後の32-msの束)

10 nm補正の0°は新版の固定2 µsで旧停止点を越え、32 msまで共通QCと幾何基準を満たした。32 msの束長は2.967 µmで、1 µsとの差は2.9 nmだった。同じ6.240 ms保存状態からの40 µsでは、仕事収支差は2、1、0.5 µsで50.4%、0.093%、0.052%。正式な0.12秒比較は1 µsを維持する。[2 µsの32 msと局所仕事収支](phase2_263_g1_pivot_screen.md#10-nm補正の2-µs再試行)

固定1 µsの10 nm補正0°は200.551 msまで束を保ち、菌体と3本目の根元付近が近接して停止した。同じ192 msの状態から切り替えた20 nm補正は204 msまで離隔と束を保った。20 nmの0°を初期姿勢から固定1 µsで120 msまで進め、共通QCに合格した。全3,001保存姿勢で暫定幾何基準を満たし、40–80、80–120 msの成立時間は各100%、最小束長は2.601、2.768 µm。菌体側の幅は71.96 msを境に縮み、遠位側の幅は100.28 msから上限を超えた。120 msの束長は2.849 µmで、最遅鎖は0.631周。判定は回転数不足で保留し、同じ軌道を152 msまで進めて開きと離隔を測る。第2鎖の初期位相0°・±5°の正式な0.12秒比較は予約55で待機中。[20 nmの120 msまでの束](phase2_263_g1_pivot_screen.md#20-nmの120-msまでの束)

20 nmの0°は152 msまで共通QCに合格し、120–152 msの全801保存姿勢で暫定幾何基準を満たした。最初の鎖が約149.719 msで1周し、直後の束長は2.618 µm。152 msでは束長2.607 µm、最遅鎖0.802周で、緩和後の回転判定は保留。菌体・第3鎖の最小離隔は86.45 nmで、同じ窓の10 nm補正の86.07 nmに近い。0°を184 msまで続け、第3鎖の回転と近接の推移を確認する。予約54の旧候補の40 ms刻み比較は取り消し、20 nm補正の0.12秒3位相比較（予約55）を残した。[20 nmの152 msまでの束と最初の1周](phase2_263_g1_pivot_screen.md#20-nmの152-msまでの束と最初の1周)

20 nmの±5°もMacで各32 msを完走し、共通QCに合格した。0°を含め各801保存姿勢で3本の束が成立した。菌体側の幅は−5°、0°、+5°の順に20.36、22.32、23.56 msで暫定上限を超え、最小束長は2.815、2.943、3.022 µm。最遅鎖は各約0.173周で、±5°の周期判定は保留する。[20 nmの位相摂動32 ms](phase2_263_g1_pivot_screen.md#20-nmの位相摂動32-ms)

接触診断用の1 µsの0°は184 msまで共通QCに合格し、開始から全4,601保存姿勢で束が成立した。152–184 msの最小束長は2.521 µmで、1ピッチを保つ幅の最小余裕は0.84 nm。184 msの最遅鎖は0.962周だった。同区間の菌体・第3鎖の最小離隔は31.41 nmで、10 nm補正の29.98 nmに近い。この保存軌道は、4 µsの試験で観測する近接や開きの局所診断に使う。[184 msの診断と4 µsの事前検査](../codex-runs/20261203_102000_phase2_issue263_generation_dt/evidence.json)

#### 検証の進め方

```mermaid
flowchart TD
    A[参照τを固定し駆動トルクを比較] --> B[通常刻み4 µsの短期検証を並列実行]
    B --> C[共通QC・仕事収支・束と回転・実測時間]
    C --> D{束・回転・数値の観測結果}
    D -->|束長低下・QC異常| E[異常時刻を照合し細かい刻みで局所再計算]
    D -->|束維持・周期不足| F[判定保留とし延長の根拠を評価]
    D -->|短期結果が延長を支持| G[4 µsの長時間検証で複数周期と初期位相の摂動を確認]
    F -->|維持とQCが延長を支持| G
    F -->|延長で区別できる仮説がない| E
    G --> H[評価を更新し候補と残る論点を整理]
    E --> H
    H -->|追加検証が必要| I[対照・計算時間・固定設定を決める]
    I --> A
    H -->|12月11日の選定判断| J[推奨候補または選定保留の根拠を提示]
```

符号付き軸変位は全段階で推進診断として保存する。

### Issue #215: 5.0 s body--flagella axis angle診断

Issue #204の2.0 s feature-study referenceと同じ2010 project tau-linked条件を、5.0 s・
`n=1,2,3,4`・attach / phase seed各3条件の36 independent runsへ延長する。目的は
body--flagella axis angleの2.0--5.0 s推移を3D / 2D時系列とwindow集約で確認することであり、
physical model、dataset、ML policyを採択・変更しない。`execution:cs10`のUser-run campaignで、
runbookは`phase2_215_5s_axis_convergence_runbook.md`を正本とする。

## Next queue

1. **Issue #245:** `2010_hex_project`のみを、固定`T=2.5e-20 N m/flagellum`・`dt_star=1e-4`で評価する。初期らせん位相は`phase_seed=0`固定で、六角環の回転のみを同一視（反射は区別）した13 attachment slot patternを、1τ（10,000 steps）screenと2.0 s（50τ、500,000 steps）mainでcs10 user-runする。新規parallel jobは`cs10_qualified`の`max_workers: auto`（実効8 workers、数値ライブラリthread=1）を使う。screen FAILでもユーザー指定の連続mainは実行可能だが、その成果物はdiagnostic-onlyであり、特徴量評価・採択・canonical化には使わない。hook angleはdiagnostic-onlyである。
2. **Issue #244:** Stage 1の60 cell short screenは完了済み。Stage 2の54-condition seed gridと、その結果に条件づくn=3/6・4-condition刻み比較は未開始であり、ユーザーの明示許可後にのみ開始する。
3. **Issue #200:** #203のprofile比較結果を受け取り、2010 projectの`dt_star`収束性を判断する。

## Current blockers

- 2015 projectのdataset候補・supported昇格・Stage B: 今回は進めない。将来再検討する場合は新たな根拠とユーザー判断が必要
- canonical model freeze: 2015 projectを候補から外した上で、#200、#205および選択する2010系候補の必要な物理QC・ユーザー承認待ち（#158のv1 r1 failure診断は現行v1 r2の5 s campaignのphysical-failure gateではない）
- dataset v2: Phase 3のcontrolled study，観測可能性，robustness，dataset freeze gate待ち
- RUN–TUMBLE: dataset v2 RUN core完了後にIssue #69で扱う
- `n_flagella>=4`: 現行training scope外．必要時はIssue #124で安定化する
- flagella-body貫通: 必要時はIssue #93で検証する

## Context routing

1. `AGENTS.md`
2. この`phase2_current.md`
3. 対象Issue / PR
4. `phase2_tasks.md`の関連decision
5. 関連するlive contract / active validation
6. 必要なconfig・schema・test・ADR
7. 必要な場合のみ`review_result.json`，Issue / PR履歴，Git履歴，generated output

長い文書，CSV，run log，`outputs/`配下は，検索して対象範囲を限定してから読む．

## Key references

- Decisions: `docs/phase2/phase2_tasks.md`
- Documentation policy: `docs/codex/phase_document_policy.md`
- 2015 Stage A: `docs/phase2/phase2_168_2015_stage_a_validation.md`
- n=3 diagnostics: `docs/phase2/phase2_158_v1_r1_nf3_proximal_diagnostics.md`
- Historical Phase 3 handoff baseline: `docs/phase2/phase2_8_phase2_to_phase3_handoff.md`
- Dataset registry: `docs/phase2/phase2_8_dataset_version_registry.md`
- Run summary contract: `docs/phase2/phase2_run_summary_contract.md`
- Issue #204 feature-study reference: `docs/phase2/phase2_204_feature_study_reference.md`
- Issue #215 5.0 s diagnostic: `docs/phase2/phase2_215_5s_axis_convergence_runbook.md`
- Issue #244 2010 hex 1τ contract: `docs/phase2/phase2_244_2010_hex_1tau_contract.md`
- Issue #245 2010 hex long-duration runbook: `docs/phase2/phase2_245_2010_hex_long_duration_runbook.md`
- Axis / feature contracts: `phase2_7_flag_helix_axis_diagnostics.md`, `phase2_8_flagella_count_feature_definitions.md`
- Model correspondence: `phase2_163_2010_potential_correspondence.md`, `phase2_167_2015_paper_conditions.md`
- ADRs: `docs/adr/`

## Maintenance rule

- Active workは原則1件，Next queueは最大3件とする
- 完了したIssue・詳細結果・parameter値・output pathを蓄積しない
- 採択判断は`phase2_tasks.md`，詳細仕様は正本へ移す
- 更新時は古くなった記述と参照を削除する
- 本文は目安として80行・4,000文字程度に保つ
