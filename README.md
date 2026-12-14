# fx-corr

FX correlator toolkit for VLBI-style dual-station processing.

## Development Purpose and Research Context

本プロジェクトの長期的な目的は、VLBI 観測および結合型干渉計観測に利用できる GPU ベースの高速 FX 相関器を開発することである。GPU 相関器は、多局・広帯域・長時間観測に対して高い処理スループットを実現できる一方で、実装初期から GPU 固有の並列化、メモリ転送、カーネル分割、数値再現性の問題を同時に扱う必要がある。そのため、本リポジトリでは GPU 実装に進む前段階として、まず CPU 上で動作する相関器を開発し、信号処理モデル、XML スケジュール解釈、遅延補償、周波数グリッド整合、出力形式を検証している。

CPU 相関器は単なる試作ではなく、GPU 相関器開発の基準実装として位置づけている。具体的には、観測 XML に記述されたアンテナ座標、天体座標、サンプリング周波数、観測周波数、sideband、rotation、clock delay/rate、process epoch/skip/length を用いて、外部から恣意的な固定値を与えずに相関処理を行う。CPU 実装で幾何学的遅延、地球自転による fringe rate、地球公転速度に由来する一次補正、clock delay/rate、integer/fractional delay correction、band alignment を明示的に扱うことで、GPU 実装時にどの処理を FFT 前、FFT 後、積分前、積分後に配置すべきかを切り分ける。

研究費獲得に向けた開発計画では、この CPU 相関器を以下の役割に使う。

- GPU 相関器の数値検証用 reference implementation として利用する。
- 既存相関器および fringe search ツールとの比較により、delay/rate/phase の符号規約と周波数規約を確定する。
- XML schedule だけから相関処理パラメータを再現できることを示し、観測運用への接続性を確認する。
- CPU 実装で処理時間、I/O 帯域、FFT 負荷、積分処理の比率を測定し、GPU 化で高速化すべき部分を定量化する。
- GPU 実装後も CPU 版を regression test として残し、GPU kernel の変更が科学的な delay/rate/phase 結果を壊していないか確認する。

現在の開発段階では、CPU 相関器により、2-bit packed raw data の復号、per-station shuffle、LSB/USB 正規化、FFT、frequency rotation、ACF/XCF 出力、clock delay/rate、幾何学的 delay/rate/accel、地球速度一次補正を含む相関処理を実装している。これにより、GPU 相関器開発に入る前に、観測モデルとデータ読み取りモデルの不整合を CPU 上で発見・修正できる状態を作っている。

今後の GPU 相関器開発では、CPU 版で確定した処理を段階的に GPU へ移植する。第一段階では raw decode、sideband normalization、integer delay shift、FFT 入力整形を GPU 化する。第二段階では batched FFT と fractional delay phase correction、frequency rotation、XCF/ACF accumulation を GPU 上で実装する。第三段階では multi-baseline/multi-station 処理、streaming I/O、観測 scan の連続処理を GPU pipeline として統合する。CPU 版はこの各段階で比較対象として使い、GPU 化による高速化と科学的再現性の両方を評価する。

This repository builds two operational binaries from the same codebase:

- `yi-corr`: auto + cross correlation (A1xA1, A1xA2, A2xA2)
- `yi-phasedarray`: phased-array synthesis (`.raw`, phased `.cor`, plots)

3.11.0 の [電離層・対流圏補正](docs/atmosphere.md) は、局別 TEC と天頂遅延・気象値を XML 定数または UTC 時系列 CSV で指定できる。群遅延と分散位相を分けて適用する。出版論文と取得状況は [reference/atmosphere/](reference/atmosphere/README.md) に保存する。観測 `.raw` は複製せず、元パスと SHA-256 で参照する。

## Features

- [局ごとに帯域幅・サンプリング周波数が異なる相関](docs/unequal-bandwidth.md): 512 MHz / 16 MHz 等の包含帯域を、同じ時間幅・周波数刻みの局別 FFT で処理する。

- XML schedule driven operation (`--sc <schedule.xml>`)
- Multi-process scan support (`<process>` entries in XML)
- Per-antenna bit-depth/level/shuffle/sideband/rotation handling
- Geometric delay + clock delay/rate + residual delay/rate model
- Band alignment for different station center frequencies
- Two separated RF bands with joint delay/rate/IF-phase calibration and transfer to faint targets ([multiband processing](docs/fx-corr-multiband.md))
- ACF/XCF/Phased product generation in one executable
- Throughput-oriented implementation:
  - rayon parallel compute
  - chunked I/O pipeline
  - process-window prefetch thread
  - FFT scratch reuse
  - Linux `posix_fadvise(SEQUENTIAL|WILLNEED)`

## Build

```bash
cd /home/akimoto/program/rust/fx-corr
cargo build --release
```

CPU allocation uses the runtime CPU affinity mask. `--cpu N` includes one
logical CPU reserved for input and output; the remaining `N-1` CPUs run
correlation workers. For example, `--cpu 30` gives 29 compute workers and one
I/O CPU. With `--cpu 1`, computation and I/O share that CPU. Without `--cpu`,
the total defaults to the available physical core count.

To compare CPU pinning at the same worker count, add `--no-affinity`:

```bash
time yi-corr --sc test.xml --raw raw --cor cor-pinned --cpu 10
time yi-corr --sc test.xml --raw raw --cor cor-unpinned --cpu 10 --no-affinity
```

Both runs use a pool of nine compute workers. With `--no-affinity`, workers, input
readers, and output processing can run anywhere within the inherited OS CPU
mask (for example, a `taskset` or cpuset restriction). `--cpu` then controls
the worker count, not a fixed CPU set; no physical CPU is reserved for I/O.
This mode ignores the affinity file and `YI_READER_CORE`, and bypasses the
cross-process CPU reservation registry, so concurrent runs may share CPUs.
Repeat the comparison in alternating order with the same input, chunk size,
and queue depth; input caching can otherwise obscure the effect of pinning.

With pinning enabled, both programs reserve CPUs for their lifetime in
`$HOME/.yi-corr`, including when `--cpu` is omitted. On Linux the allocator
prefers physical cores unused by other cooperating processes, then uses free
SMT siblings as needed. `--cpu N` reserves exactly N logical CPU IDs, including
I/O, within the inherited allowed mask. Unused siblings remain available.
On a 32-logical-CPU host, two jobs can use `--cpu 15` each, or 15 and 17.
The main thread is restricted before spawning workers/readers so auxiliary
threads inherit the same allowed set.
Existing processes keep their assignments when another process starts.
No other process's CPU mask or system CPU settings are changed.

If the requested count exceeds the free CPUs in the allowed set, the program
exits with an explanatory error. No extra CPUs are withheld. An advisory lock
serializes registry updates; normal exit releases the claim, and the next run
removes dead-process entries.
On Linux, unused sibling claims from already-running older versions are
reconciled against their thread masks without changing those masks. The
registry does not exclude other applications from these CPUs. SMT execution
resources, disk, memory bandwidth and power/thermal limits remain shared
resources. See
[CPU affinity and concurrent execution](docs/fx-corr-affinity.md).

Both programs automatically overlap RAW reads with input preparation when
compute workers spend enough time waiting for data. With `--cpu 10`, the
reader stays on its I/O CPU. One of the nine pool workers can prepare the
next delay window and collect the previous block's bit statistics while
up to eight workers process FFTs. All nine can return to FFTs when the input
speeds up. With one or two CPUs, the reader always handles preparation.
The same packed buffers are reused throughout. Look for `Input preparation:`
and `RAW read/preparation overlap` in the detailed log.

For either program, add `--cpu-auto` to adapt the number of simultaneous
compute jobs to measured input supply. `--cpu N` remains the total CPU limit,
including the reserved I/O CPU. The worker pool stays allocated; fewer jobs
let unused workers wait. Input reads, delay preparation, bit histograms and compute time are
sampled throughout the run, so an initially fast cached region does not fix
the choice for the whole observation. Changes appear as `CPU auto: compute-jobs`.
This balances work under variable input; it does not guarantee shorter elapsed
time or constant CPU utilization. The `Pipeline waits` line separates time
spent waiting for input (`recv-wait`) from time the reader spends waiting to
hand off or reuse buffers (`reader-queue-wait`). The timings overlap.
See [CPU and storage tuning](docs/fx-corr-cpu-auto.md).


Both programs distribute runs of adjacent FFT frames to available workers
within each input chunk. The RAW output remains in time order. Parallel
accumulation can change the last bits of floating-point sums.

The automatic chunk target is 8 MiB per input pair, independent of the XML
integration interval. For long FFTs, the target grows toward eight frames per
compute worker, up to 16 MiB. Chunks contain 1 to 32768 frames, with two
ready chunks and four reusable buffer slots by default. Integer-delay
boundary samples are included as needed. `--chunk-frames` and
`--pipeline-depth` override these defaults. Linux pins input readers and output
writes to the I/O CPU and excludes it from the compute workers' CPU list.
These are logical CPU assignments; SMT siblings can share a physical core.
The operating system's file cache is separate from the application's buffers.

Use `--read-batch-mib 256` to read larger contiguous packed windows per
antenna while keeping compute chunks small. This reduces file switching for
paired HDD input. Each window stops at the integration boundary and is reused;
up to twice the specified MiB is added to the existing buffer budget. It also
adds a packed-memory copy, so the default remains 0 until measured on the
target storage. The maximum is 1024 MiB per antenna. Batch refill overlaps
queued computation; it does not require a full-reservoir startup wait.
In this mode `Input read calls` includes batch refill and copies to compute
blocks; its byte numerator is delivered logical input, not physical disk traffic.

Use `--buffer-seconds 3` to prefill three seconds of observation data before
computing, then replenish consumed slots concurrently with later computation.
This replaces `--pipeline-depth` and cannot be combined with `--cpu-auto`.
The capacity includes integration-boundary chunks; the producer and current
compute block need two additional reusable slots. Initial fill time is included
in total elapsed time. `RAM ready` reports remaining prepared observation time,
not allocated RSS. See [reservoir validation](docs/fx-corr-ram-reservoir.md).

Binaries are created under `target/release/`:

- `target/release/yi-corr`
- `target/release/yi-phasedarray`

Install the Cargo subcommand once:

```bash
cargo install --path .
```

After that, plain `cargo fx-corr` runs the project install command and then installs the versioned `yi-corr` binary:

```bash
cargo fx-corr
# runs: cargo install --path .
# also installs yi-corr-vX.Y.Z into `$CARGO_HOME/bin` or `~/.cargo/bin`
```

The versioned binary step is also available explicitly:

```bash
cargo fx-corr install-versioned
```

Cargo build-target names cannot contain dots, and `cargo install --path .` only
installs declared Cargo bin targets. The versioned binary is therefore produced
by copying `target/release/yi-corr` after the normal release build.

## Quick Start

### 1) Create a template XML

```bash
target/release/yi-corr --mkxml
```

This writes `example.xml` in the current directory.

### 2) Run correlation

```bash
target/release/yi-corr \
  --sc test.xml \
  --raw raw \
  --cor test/
```

### 3) Create a virtual-telescope raw stream

```bash
target/release/yi-phasedarray \
  --sc test.xml \
  --raw raw \
  --output phased
```

`yi-phasedarray` shares yi-corr's raw decode, sideband normalization,
integer/fractional delay, fringe phase, and XML-frequency-grid processing.
After that common stage, yi-corr forms and integrates `X1 * conj(X2)`, while
yi-phasedarray coherently adds the corrected voltages, performs the inverse
FFT, requantizes them, and writes a new raw stream:

```text
corrected_voltage = normalized(w1 * X1 + w2 * X2)
```

The generated raw stream can be used as a virtual station in a later yi-corr
run. Use `--phased-name NAME` to change its station/file name. The default is
`YAMAGU66`.

For VSREC LSB input, inspect the generated stream with the same native decode
parameters as the original antenna data. `vdif2spec` does not read the sidecar
metadata automatically, so use for example:

```bash
vdif2spec --vdif YAMAGU66_<TAG>.raw --vsrec --sideband LSB
```

## How input files are resolved

By default, input raw files are auto-resolved from:

- `--raw <DIR>`
- station names from XML (`<station><name>...`)
- epoch tag (`YYYYDDDhhmmss`)

Expected pattern:

- `<DIR>/<ANT1_NAME>_<YYYYDDDhhmmss>.raw` or `.vdif`
- `<DIR>/<ANT2_NAME>_<YYYYDDDhhmmss>.raw` or `.vdif`

Fallback station names are `YAMAGU32` and `YAMAGU34`.
When processing all schedule scans, a scan with missing input files is reported
as an error and skipped; processing continues with the next scan.

You can override auto-resolution with explicit files:

```bash
--ant1 /path/to/ant1.raw --ant2 /path/to/ant2.raw
```

## Schedule XML (supported structure)

The parser reads the first `<process>` as default, and can run all `<process>` entries sequentially.

Important nodes:

- `<station key="A">`
  - `<name>`, `<pos-x>`, `<pos-y>`, `<pos-z>`, `<terminal>`
- `<clock key="A">`
  - `<delay>`, `<rate>` (seconds, seconds/second)
  - optional `<epoch>` clock-reference UTC (`delay` is interpreted at this epoch, then propagated to each process epoch using `rate`)
- `<terminal name="...">`
  - `<speed>` (Hz), `<bit>`, `<level>`
- `<shuffle key="A">`
  - 32-entry permutation
- `<source name="...">`
  - `<ra>`, `<dec>`
- `<stream>`
  - `<frequency>` (Hz), `<fft>` (optional), `<label>` (optional)
  - optional `<inband>N</inband>` power-of-two sub-band output split
  - optional `<pulsar>` pulse-phase folding model
  - `<special key="A"><rotation>...</rotation><sideband>LSB|USB</sideband></special>`
- `<process>`
  - `<epoch>YYYY/DDD HH:MM:SS</epoch>`
  - `<skip>` (optional, s)
  - `<length>` (optional, s)
  - `<object>` (optional)
  - `<stations>` (optional station key string, e.g. `AB`)

## Multi-process behavior

If XML contains multiple `<process>` entries and you do not pass overriding scan controls, the tool runs all scans sequentially.

Automatic all-process mode is enabled only when all of these are unset/default:

- `--process-index` (hidden advanced option)
- `--epoch`
- `--ra`
- `--dec`
- `--length`
- `--skip` must be `0`

For `yi-corr`, every scan prints a short source/baseline/parameter summary and
progress. Full parameter tables and diagnostics for **all** scans are saved in
the run's compressed `.info` file, including scans after the first.

For `yi-phasedarray` process 2+ logs:

- compact logs are used
- `Antenna Parameters` are still printed for each process
- `Global Parameters` are omitted in compact mode

## Output files

### yi-corr

`yi-corr` writes ACF and XCF products together:

- `<ANT1>_<ANT1>_<TAG>_<LABEL>.cor`
- `<ANT1>_<ANT2>_<TAG>_<LABEL>.cor`
- `<ANT2>_<ANT2>_<TAG>_<LABEL>.cor`
- `yi-corr_<START_TAG>_<NANOSECONDS>_<PID>.info` (ZIP/Deflate run details, containing UTF-8 `info.txt`)

The console shows the source, baseline, epoch, skip/duration, FFT, sampling,
input bits/sidebands, observing frequency/bandwidth, integration, delay/rate
settings, model, CPU allocation, output location, progress and completion.
Each `[done]` line includes scan wall time (`elapsed`), processing time
(`compute`) and the time computation waited for input (`recv-wait`).
Initialization, prefill and output also contribute to elapsed time.
If the scan window contains no complete FFT frame, `[skip]` reports the
input sizes and available duration.
Integration is shown as the actual seconds per sector together with the
requested rate in Hz. Redirected output uses complete lines; progress is
throttled to once per 10 seconds plus the final update.

Detailed `[info]` records, XML/antenna parameter tables, model diagnostics,
timing, warnings and errors are saved automatically in the `.info` file under
`--cor`. One invocation creates one file covering every scan and multiband
pass. Filenames include nanoseconds and PID to avoid overwriting concurrent
runs. You can open the ZIP as soon as its path appears:

```bash
zipcat cor/yi-corr_<START_TAG>_<NANOSECONDS>_<PID>.info | less
zedit cor/yi-corr_<START_TAG>_<NANOSECONDS>_<PID>.info
# A standard ZIP reader also works:
unzip -p cor/yi-corr_<START_TAG>_<NANOSECONDS>_<PID>.info info.txt | less
```

The archive uses ordinary ZIP32 with one non-encrypted Deflate member, so
`zipcat` does not need a member argument. In zedit's Open dialog, select
"All files" to see `.info`; passing the path on the command line also works.
The current zipcat Bash completion lists `.zip` only, so enter `.info` paths
explicitly. During a run, reopen the file to see new records. The program
atomically replaces the ZIP at the first intermediate progress update of
each scan, on subsequent progress updates at least 10 seconds apart, at
scan completion and on exit. After Ctrl+C, the last published ZIP remains
readable. The most recent unsaved records may be missing. Only normal
completion and handled failures add a final `# status=ok` or `# status=error`.

Version `3.10.4` produced gzip `.info` files. They remain readable with
`gzip -dc old.info`. To create a ZIP copy for zipcat/zedit while preserving
the original, use `python3 tools/info_to_zip.py old.info --output old.zip.info`.
The saved frequency-validation references retain their original gzip files.

### yi-phasedarray

#### 目的と処理結果

`yi-phasedarray` は山口の YAMAGU32 と YAMAGU34 の電圧を同じ波面の到着時刻と位相に
そろえて加算し、仮想局 YAMAGU66 の記録を作る。後段の VLBI 相関器では、この記録を
1局の電圧として第3局と相関し、積分できる。共通 RF グリッド上の補正済み電圧を
`X1c`、`X2c` とすると、出力は次の加重和である。

```text
Y(f,t)   = w1 * X1c(f,t) + w2 * X2c(f,t)
```

この和を出力局の記録周波数へ戻し、逆 FFT と再量子化を経て
`YAMAGU66_<TAG>.raw` に保存する。

#### yi-corr と共通な部分、異なる部分

両プログラムは raw file の解釈から補正済み FFT を得るまで同じ経路を使う。

1. XML の process、station、terminal、clock、source、sideband、rotation を読む。
2. `<station-name>_<YYYYDDDhhmmss>.raw` を解決する。
3. 物理的な32-bit word境界を保ったまま shuffle と level map を使って復号する。
4. 幾何学遅延、局時計、指定した大気モデルから各 FFT の読み出し位置を求め、整数サンプル遅延を追跡する。LSB は共通の USB 規約へ変換する。
5. FFT 前の各サンプルでフリンジ位相を回転する。各局の LO オフセットのうち1ビン未満の残差もここで補正する。
6. FFT 後、整数ビン分の LO オフセットを共通 RF グリッドへ写し、両局の実測帯域が重なるビンを選ぶ。
7. ビンごとの位相傾斜でサンプル未満の遅延を補正し、電離層モデル指定時はその分散位相も適用する。

yi-corr は `X1c * conj(X2c)` を積分して `.cor` を作る。yi-phasedarray は同じ
電圧から加重和を作り、出力局の整数ビン配置、サンプルごとの LO 位相、sideband を復元して
再量子化する。`--phased-diagnostics` の2局の自己相関と相互相関も同じ FFT を使う。

#### 基準局と符号規約

- XML baseline は `reference-corrected` の順序、例えば `K-L` を使用する。
- gain phase calibration では K を変更せず、補正量を L の clock に加える。
- 幾何学遅延は ant2-ant1 規約で評価し、実際に遅延させる側と residual correction
  target はログへ明示する。
- `reference_station` は合成位相と仮想局 ECEF の基準であり、物理的な2局の中点ではない。
- `native_format_station` は出力 bit/level/shuffle/sideband/rotation を継承した局である。
  位相基準局と packed-format 継承局は一致するとは限らない。
- 出力グリッドは現在、`abs(rotation)` が小さい局を選ぶ。同率なら ant1 である。

後段の XML に仮想局を登録するときは `.raw.meta` の `reference_station` と
`reference_ecef_m` を使い、packed data の読取りには `native_format_station`、
`bit`、`level`、`shuffle_external`、`sideband`、`rotation_hz` を使う。
yi-corr は入力 RAW に付属する `.raw.meta` からこれらの記録形式と開始サンプルを読み込む。
途中から合成した RAW も元の scan epoch で第3局と相関できる。局位置と時計モデルは
位相基準局のものを XML に設定する。

#### 重みと出力量子化

相対電圧重みの優先順位は次のとおりである。

1. `--sefd`: `w = 1/SEFD`
2. `--diameter` と `--eta`: 有効面積と Tsys から SEFD を計算し `w = 1/SEFD`
3. 上記がなければ `w = gain/Tsys`

各オプションは `--tsys ant1:... ant2:...` のように局別指定できる。絶対値が非常に
小さい SEFD 重みでも量子化器を潰さないよう、`w1/w2` の比を保存した共通
`voltage_scale` を掛け、独立雑音の期待 power が出力 level map の平均 power に
一致するよう正規化する。したがって `.raw.meta` の `weight_ant1/2` は実際に
加算した有効電圧重みであり、`voltage_scale` は共通正規化係数である。

重みは感度比を与えるが、誤った相対位相を修復しない。coherent gain を得るには
delay、rate、acceleration、定数位相が十分に補正されていなければならない。

#### 通常合成の実行

```bash
yi-phasedarray \
  --sc S25302A_2_KL.xml \
  --raw ../raw \
  --output phased_array \
  --phased-name YAMAGU66 \
  --cpu 16
```

複数 `<process>` を含み、`--process-index/--epoch/--ra/--dec/--length/--skip` で
上書きしなければ全 process を XML 記載順に処理する。`--output` を省略すると current
directory に書く。`--usb` は外部 USB storage 向けの I/O tuning であり、電波の
USB sideband 指定ではない。

主なオプションは以下である。

| Option | 意味 |
|---|---|
| `--sc XML` | station/source/clock/process を含む schedule |
| `--raw DIR` | 入力 raw directory |
| `--output DIR` | raw、meta、diagnostic の出力先 |
| `--phased-name NAME` | 仮想局名。default `YAMAGU66` |
| `--cpu N` | I/O 用1論理CPUを含む総数。通常は計算に N−1、入力待ちが続くと1個を準備に回す。N=1 は共用 |
| `--cpu-auto` | 入力待ちに応じて同時計算数を調整。CPU の予約数は維持。 `--buffer-seconds` と併用不可 |
| `--no-affinity` | 計算 worker 数を維持し、CPU 固定・プロセス間 CPU 予約を解除。OS の許可 CPU 集合内で実行 |
| `--chunk-frames N` | 内部読み込み単位。XML の積算時間とは独立。既定は2局合計約8 MiB、長い FFT では約16 MiB まで拡大 |
| `--usb` | USB 接続 storage 向けの読み出し調整 |
| `--tsys/--gain/--sefd/--diameter/--eta` | 局別の感度重み |
| `--phased-diagnostics` | 入力 ACF、短基線 XCF、合成前量子化 ACF、plot を追加 |
| `--gain-phasecal` | gain scan から自動位相較正して全 scan を合成 |
| `--phased-validation` | 3局 closure を使った完全な NPZ 検証を実行 |

#### raw と sidecar metadata

- `YAMAGU66_<TAG>.raw` (phased time-series)
- `YAMAGU66_<TAG>.raw.meta` (virtual-station reference and packed-data format)

The raw file is first written as `.raw.part`, size-checked, and renamed to
`.raw` only after successful completion. The output restores the bit depth,
level map, physical shuffle ordering, sideband, and rotation metadata of the
antenna selected as the output frequency grid, so it can be read directly by
the same VSREC tools as the input. Absolute SEFD/gain weights are
voltage-normalized before
requantization so that their ratio is retained without collapsing the output
quantizer occupancy.

Optional `--phased-diagnostics` also writes:

- `YAMAGU66_YAMAGU66_<TAG>_phasedarray.cor`
- `<ANT1>_<ANT1>_<TAG>_phasedarray.cor`
- `<ANT1>_<ANT2>_<TAG>_phasedarray.cor`
- `<ANT2>_<ANT2>_<TAG>_phasedarray.cor`
- `YAMAGU66_<TAG>_phased_auto_spectrum.png`
- `YAMAGU66_<TAG>_phased_spectrum_amplitude.png`
- `YAMAGU66_<TAG>_phased_autocorrelation.png`

`--output DIR` selects the destination directory. If omitted,
yi-phasedarray writes to the current directory.

sidecar の主要 field は次のとおりである。

| Field | 用途 |
|---|---|
| `software_version` | 生成に使用した yi-phasedarray version |
| `voltage_model` | 電圧の遅延・周波数補正方式を識別する値 |
| `schedule` | 合成時に指定した XML。基準局の時計モデルの参照先 |
| `epoch_utc/output_tag/source` | scan の時刻と天体 |
| `first_sample` | `epoch_utc` から数えた最初の出力サンプルの番号。正確な開始時刻は `epoch_utc + first_sample / sampling_hz` |
| `reference_station/reference_ecef_m` | 仮想局の位相・座標基準 |
| `native_format_station` | packed-data format を継承した入力局 |
| `sampling_hz/observing_frequency_mhz/rotation_hz` | 周波数規約 |
| `sideband/bit/level/shuffle_external` | raw decoder に必要な全 format |
| `fft/frames/samples/duration_s` | 出力長と完全性検査 |
| `input_ant1/input_ant2` | provenance |
| `weight_ant1/weight_ant2/voltage_scale` | 実際に使用した合成重み |

`shuffle_external` は内部 FFT buffer の順序ではなく、入力 XML/`--shuffle` と同じ
外部表示順の32-entry permutation である。`level` は code index 順で、2 bit なら
`00, 01, 10, 11` に対応する。`sideband` は inverse FFT 後に native representation へ
戻した raw の sideband である。この3項を別々の局から混ぜず、必ず
`native_format_station` の1組として扱う。

出力は最初に `.raw.part` へ書き、期待 byte 数

```text
expected_bytes = frames * fft * bit / 8
```

と一致した場合だけ `.raw` へ rename する。
同じ sampling、bit depth、nominal duration なら入力と出力の期待容量も同じになる。例えば
`1.024e9 sample/s`、2 bit、3600 s なら

```text
1.024e9 * 2/8 * 3600 = 921600000000 bytes
```

である。比較すべきなのは `ls` の見た目だけでなく、この理論値、meta の
`frames/samples/duration_s`、実 file size の4者である。入力末尾に余分な byte がある場合や、
指定時間が FFT frame の整数倍でない場合は入力 file 全体と同じになるとは限らない。

明示した process length は delay seek で入力末尾を越えても scan 長を短縮せず、利用不能な境界 sample だけ zero padding
する。したがって正常終了した raw と meta の `frames/samples/duration_s` は一致する。

`vdif2spec` は sidecar を自動では読まない。入力局が VSREC LSB なら、出力も
meta に従って同じ native decoder を指定する。

```bash
vdif2spec \
  --vdif YAMAGU66_<TAG>.raw \
  --fft 8192 \
  --cpu 16 \
  --output \
  --vsrec \
  --sideband LSB
```

`--vsrec` の有無や sideband を変えて都合のよい spectrum を選んではならない。
meta の `shuffle_external`、`level`、`sideband` と一致する条件を1つだけ使う。
maser が4分割される、512 MHz band の反対側へ移る、spectrum が鏡像になる場合は、
まず decoder の shuffle/level/sideband が meta と一致しているか確認する。

#### 合成結果を何で検証するか

単一局 spectrum が自然に見えることだけでは coherent phasing の証明にならない。
最低限、次の順序で検証する。

1. `vdif2spec` で入力2局と仮想局を同じ FFT、同じ native format で比較する。
2. `--phased-diagnostics` の短基線 XCF で、補正後の relative phase が安定しているか確認する。
3. 独立した第3局 H との長基線で `V1H`、`V2H`、`Vphased,H` を測る。
4. `Vphased,H` が重み付き予測 `w1*V1H + w2*V2H` と高い coherence を持ち、
   component 単局より感度が改善するか確認する。
5. input/phased ACF、closure phase、再量子化前後の scale も同時に確認する。

回帰試験 `cargo test phased_raw_preserves_native_voltages_and_long_integration_sensitivity`
は、既知の遅延・周波数ずれを与えた電圧から合成 RAW の振幅と位相を測る。
さらに独立した受信機雑音を含む模擬3局データで、2 bit 再量子化後の120秒間の
残留遅延、フリンジレート、コヒーレンス、単局に対する S/N 比を検証する。

この完全な検査を自動化するのが後述の `--phased-validation` である。短基線
Y32-Y34 の S/N が高いことだけでは、Y66-H の coherent gain を保証しない。110 m の
短基線では連続波や共通環境成分も拾い得るため、873 km 級の独立基線を最終判定に使う。

#### 自動 gain phase-reference workflow

For a normal `target -> gain -> target -> gain ...` schedule, yi-phasedarray can
solve the Y32--Y34 gain phase and then synthesize every target and gain scan in
one unattended command:

```bash
nohup yi-phasedarray \
  --sc S25302A_KL.xml \
  --raw ../raw \
  --output phased_array \
  --phased-name YAMAGU66 \
  --gain-phasecal \
  --gain-source NRAO530 \
  --gain-reference-key K \
  --gain-corrected-key L \
  --gain-fringe-length 10 \
  > yi-phasedarray_phasecal.log 2>&1 &
```

`--gain-fringe-length` の単位は秒ではなく correlator sector 数である。XML の `<stream><output>` が 1 Hz（1 sector = 1 s）なら、`10` は10秒となる。

この mode は schedule 中から `--gain-source` と一致する K-L scan を集め、K を固定したまま
L の clock polynomial だけを更新する。gain scan と target scan が交互に並ぶ場合も、fit の
時刻軸には各 sector の絶対 UTC を使うため、scan 間の空白時間を詰めない。最終的には補正後
schedule を使って該当する K-L の gain と target を時刻順に合成する。

frinZ の phase fit と clock への変換は次の規約である。frinZ の通常の結果表に表示される
`Phase` は degree だが、`--search rate` と `--search acel` はその値を内部で radian へ
変換して unwrap し、

```text
phi(t) = c0 + c1*t                    (rate candidate)
phi(t) = c0 + c1*t + c2*t^2           (acceleration candidate)
```

を fit file に出力する。したがって fit file の `# Fitted: y = ...` の係数は radian 系であり、
表示表の degree を yi-phasedarray が勝手に再解釈しているわけではない。frinZ 自身が出力する
`Corrected Rate = c1/(2*pi)` と `Corrected Acel = c2/pi` をそのまま読み、観測周波数
`f_ref` で L の clock へ

```text
phase_delay = c0 / (2*pi*f_ref)
delta_rate = Corrected_Rate / f_ref
delta_accel = Corrected_Acel / f_ref
```

として加える。group delay はこれとは別に peak search の residual delay 中央値を
`sampling_hz` で秒へ変換する。最終 delay increment は `group_delay + phase_delay`
である。fit epoch は最初の gain window の絶対 UTC で、既存の L clock はまずその epoch へ
伝播してから差分を加える。`c0` 由来の phase delay には `1/f_ref` の整数 ambiguity が
ある一方、peak の group delay が広帯域遅延 branch を決める。

自動 mode では schedule 全体を一貫して扱うため、`--ant1/--ant2`、
`--process-index/--epoch/--ra/--dec/--length/--skip` による scan override は禁止される。
また `--phased-validation` および手動 `--gain-uncalibrated-sc` comparison とは同時に
使わない。

`--gain-source` must exactly match the gain scan `<object>` name. The workflow
uses only ordered `K-L` processes for the solution and leaves K unchanged. It:

1. correlates every gain scan as XCF-only `gain_phasecal_off.cor`;
2. merges those files without changing their absolute sector timestamps, so
   gaps between scans remain gaps on the fit time axis;
3. runs ordinary delay-rate `frinZ --search peak --length N --loop M` without
   `--frequency`, collects one residual delay per window, and selects their
   median (also recording all values, MAD, minimum, and maximum);
4. adds that median group delay to L in an intermediate XML and re-correlates
   every gain scan as `gain_delay_on.cor`;
5. merges the group-delay-corrected products and independently runs
   both `frinZ --search rate` and `frinZ --search acel` (without guessing from
   observation duration);
6. uses the `Corrected Rate` and `Corrected Acel` values emitted by frinZ directly.
   The fitted constant phase is radians and supplies the phase-delay term
   `c0/(2*pi*f)`. Each candidate clock is applied to L and every gain scan is
   re-correlated;
7. runs a fresh `frinZ --search peak` on both candidate data sets, unwraps the
   residual phase sequence, and records phase standard deviation/RMS, residual
   rate RMS, delay MAD, median S/N, and BIC. The minimum-BIC model is selected,
   so acceleration must improve the residual variance enough to justify its
   extra parameter;
8. writes the selected XML, publishes the already computed selected candidate
   as `gain_phasecal_on.cor`, and synthesizes every K-L target and gain process
   with that clock polynomial.

候補比較で使う phase は、候補適用後の `.cor` に対して再度 peak search した結果であり、
fit に使った元 phase の机上残差ではない。window 数を `n`、unwrap 後の phase residual
平方和を `RSS`、parameter 数を rate で `k=2`、acceleration で `k=3` として、

```text
BIC = n * ln(RSS/n) + k * ln(n)
```

を比較する。標準偏差だけでなく extra parameter の罰則を含むため、観測時間の長短を
手作業で判定せず、二次項が実際に residual を十分減らしたときだけ acceleration を選ぶ。
最終 `gain_phasecal_on` の phase が0 degree付近になるのは、同じ gain data から求めた
`c0/rate/acel` を再相関に適用した期待結果であり、phase を0へ固定して書いたものではない。

最初の `--search peak` は広帯域 group delay branch を測る delay-rate search であり、
tone の周波数 fringe search ではない。この段階では実装どおり `--frequency` を渡さない。

The input XML is never overwritten. By default the corrected schedule is
`<output>/<schedule-stem>_L_phasecal.xml`; select another path with
`--phasecal-schedule-output`. Intermediate and verification products are in
`<output>/gain_correlation/`:

- per-scan `gain_phasecal_off.cor`, `gain_delay_on.cor`, rate/acel candidate, and selected `gain_phasecal_on.cor` files;
- `<Y32>_<Y34>_gain_phasecal_merged.cor` for peak search;
- `<Y32>_<Y34>_gain_delay_on_merged.cor` for both rate and acceleration searches;
- merged rate/acel candidate `.cor` files used for the residual comparison;
- the intermediate median-group-delay XML;
- `frinZ/acel_search/*_step1_linear.txt` and `*_step1_quadric.txt` plus their plots;
- `gain_phasecal_solution.txt`, including fit coefficients, exact clock
  increments, old/new L polynomial values, paths, and the phase-delay ambiguity.

計算量を明確にすると、gain raw に対する XCF は原則として4系列である。

1. 未補正 `gain_phasecal_off`
2. group delay 補正後 `gain_delay_on`
3. rate 候補 `gain_rate_candidate`
4. acceleration 候補 `gain_acel_candidate`

`gain_phasecal_on` は選択された3または4の完成済み file を検査して copy するため、第5の
相関処理ではない。その後に全 target/gain scan の複素電圧合成を行う。したがって1時間の
gain scan が単独相関で2時間かかる環境なら、初回の較正部分は概ね4回分を見込む。ただし
resume により完了系列は再実行しない。

`gain_phasecal_solution.txt` は判断を再現する監査 file である。特に確認すべき field は
以下である。

| Field | 意味 |
|---|---|
| `peak_delay_samples_*` | 全 peak window、中央値、MAD、最小・最大 |
| `group_delay_s` | L に加えた広帯域 group delay |
| `phase_unit/phase_c0_rad` | fit file と同じ phase 単位と選択候補の c0 |
| `frinz_corrected_rate_hz` | frinZ が出力した選択候補の rate |
| `frinz_corrected_accel_hz_s` | frinZ が出力した選択候補の acceleration |
| `selected_model` | `rate` または `acel` |
| `rate_*` / `acel_*` | 両候補の residual 統計と BIC |
| `old_* / new_*_at_fit_*` | fit epoch における L clock の変更前後 |
| `*_schedule` / `*_cor` / `*_fit` | 再現に必要な全 file path |

The workflow writes `<output>/gain_correlation/gain_phasecal.resume` atomically through a `.tmp` file after every completed scan. Re-running the identical command validates and reuses complete phasecal-off, group-delay, rate candidate, acceleration candidate, selected, and phased products instead of repeating their correlation or phased synthesis. A pre-resume `gain_phasecal_off.cor` is also adopted when its header, sector count, FFT size, and exact file length prove that it is complete. The resume fingerprint includes the input XML contents and command conditions; if either changes, yi-phasedarray stops instead of mixing incompatible products. Move or delete `gain_phasecal.resume` only when intentionally starting a new calibration.

Each gain scan sector count must be divisible by `--gain-fringe-length`, which
prevents a frinZ integration window from crossing a target/gain scan boundary.
At least four windows are required for the quadratic fit and statistical comparison. Set `YI_FRINZ` when
the desired frinZ executable is not on `PATH`. The `c0` term remains a phase delay ambiguous by one observing-frequency cycle (`1/f`), while the median peak result supplies the measured group-delay branch. The median is deliberately used instead of the mean so that isolated low-S/N or wrong-peak windows do not move the applied delay. The generated
XML uses an absolute clock epoch, so leave `YI_CLOCK_EPOCH_MODE` unset (the
default is `clock`).

##### resume と長時間運転

`gain_phasecal.resume` は各 scan 完了後に `.tmp` へ書いて fsync し、atomic
rename する。再実行時は command condition と入力 XML 内容から作った fingerprint を
照合し、さらに各 `.cor` の magic、station/source、FFT、sector count、期待 file size
を検査する。raw は sidecar の frames/fft/bit から期待 byte 数を検査する。

再利用単位は phasecal-off scan、group-delay scan、rate candidate scan、acel
candidate scan、selected on scan、phased raw scan である。途中で process が停止しても
同じ command をそのまま再実行すれば、完了済みの2時間相関をやり直さない。
group-delay solution が変われば stage 3以降、rate/acel solution が変われば candidate
以降、selected model が変われば final on/phased だけを無効化する。

XML や command 条件を変更したのに古い結果を混ぜることは許可せず停止する。意図的に
別条件で最初から計算するときだけ resume file と対応する candidate 生成物を別 directory
へ移すか削除する。通常の再開では resume を消さない。

##### 実データでの確認コマンド

group delay だけの結果と最終結果を同じ条件で比較する。

```bash
frinZ \
  --in phased_array/gain_correlation/YAMAGU32_YAMAGU34_<TAG>_gain_delay_on.cor \
  --length 10 --loop 100000 --add --search peak

frinZ \
  --in phased_array/gain_correlation/YAMAGU32_YAMAGU34_<TAG>_gain_phasecal_on.cor \
  --length 10 --loop 100000 --add --search peak
```

期待される違いは次のとおりである。

- `gain_delay_on`: group delay は0 sample付近だが、定数 phase、rate、曲率は残り得る。
- `gain_rate_candidate`: 定数 phase と一次傾斜を補正した候補。
- `gain_acel_candidate`: 定数 phase、一次傾斜、二次曲率を補正した候補。
- `gain_phasecal_on`: BIC で選んだ候補。gain phase は0 degree付近が正常。
- target の Y66 raw: gain solution を転送した結果であり、天体 visibility phase は一般に0ではない。

frinZ の表示が `0.000 deg` でも、丸めである可能性がある。solution file の
`rate_phase_std_rad` または `acel_phase_std_rad` を見れば、内部 residual
が厳密な0か表示桁以下か判別できる。

##### 適用限界と失敗時の切り分け

- この較正は K-L 間の phase が gain scan 間で滑らかな clock polynomial として
  target 時刻へ転送できることを仮定する。急激な大気変動、局発位相 jump、source
  structure、scan 間の coherence loss は自動的には解決しない。
- 12 GHz でも対流圏を常に無視できるとは限らない。短基線 K-L で共通 mode なら
  相殺されやすいが、独立長基線の検証には EOP と大気条件の影響が残り得る。
- gain source の S/N が低い場合は window を長くする。ただし `--gain-fringe-length`
  は sector 単位であり、各 scan sector 数を割り切る必要がある。
- peak delay が window ごとに別 branch へ飛ぶ場合、median だけを信用せず
  `peak_delay_samples_all`、MAD、RFI、bandpass を確認する。
- on phase が0でも coherent amplitude が増えない場合、shuffle/level/sideband、
  weight ratio、量子化、長基線 closure を調べる。0 phase は必要条件だが十分条件ではない。
- maser spectrum が4分割される場合は位相較正より先に raw packed format を疑う。
- `no EOP file` warning を放置した結果と精密測地モデルを同等とみなさない。
- yi-phasedarray は現在2入力を1仮想局へ合成する。多局 phased array はこの2局合成を
  そのまま任意局数へ一般化した実装ではない。

#### Gain phase-calibration before/after correlation

After deriving the Y32--Y34 residual delay/rate/acceleration from the gain
source, keep the original gain XML and write a second XML in which only the
Y34 (`L`) clock polynomial is corrected. `yi-phasedarray` can correlate the
same gain raw data with both XMLs before synthesizing the calibrated virtual
station:

```bash
yi-phasedarray \
  --sc gain_Y34_phasecal.xml \
  --gain-uncalibrated-sc gain_original.xml \
  --gain-reference-key K \
  --gain-corrected-key L \
  --raw ../raw \
  --output phased_array \
  --phased-name YAMAGU66
```

`--sc` is the calibrated XML used for the final phased raw.
`--gain-uncalibrated-sc` is the otherwise-identical XML before adding the gain
fringe solution. The command verifies that process time/source, baseline order,
source coordinates, ECEF positions, sampling/FFT, packed-data format, band,
sideband, rotation, EOP, and the K clock agree. The baseline must be ordered
`K-L`; K must be unchanged and L must differ. This prevents a reversed fringe
sign or accidental modification of the reference station.

For every gain process entry, only the two XCF files required by frinZ are
written below `<output>/gain_correlation/`:

- `YAMAGU32_YAMAGU34_<TAG>_gain_phasecal_off.cor`
- `YAMAGU32_YAMAGU34_<TAG>_gain_phasecal_on.cor`

The normal geometric delay and the original XML clock are active in both
products. Here `off/on` means only the additional gain-derived L clock
calibration. After writing the comparison pair, synthesis continues with the
calibrated `--sc` XML. Use `--gain-correlation-directory DIR` to override the
comparison destination. A gain-only multi-process XML processes all gain scans;
the hidden diagnostic `--process-index` selects one scan.

#### Three-station phased visibility validation

`tools/phased_visibility_validation.py` combines the complete correlation set
for a two-antenna phased station and an independent reference station into one
compressed NumPy archive. For YAMAGU32 + YAMAGU34 phased as YAMAGU66 against
HITACH32, the required products are:

- YAMAGU32--YAMAGU34, YAMAGU32--HITACH32, and
  YAMAGU34--HITACH32 XCFs;
- YAMAGU66--HITACH32 XCF;
- YAMAGU32, YAMAGU34, HITACH32, and YAMAGU66 ACFs.

自動 gain phasecal と3局 validation は同一 command にはしない。phasecal を先に完了し、
`gain_phasecal_solution.txt` の `corrected_schedule` を `--sc` に指定して、別 command で
`--phased-validation` を実行する。これにより検証用の Y66 も選択済み L clock を使う。
選択 process には後述の3本の closure baseline が必要である。phasecal 用 XML が K-L だけなら、
生成 XML の L clock polynomial を対応する K-L-H validation schedule へ移してから実行する。

The unattended path is a single yi-phasedarray command:

```bash
yi-phasedarray \
  --sc S25302A_2_KLH.xml \
  --raw ../raw \
  --output phased_array \
  --phased-name YAMAGU66 \
  --phased-validation
```

The selected XML scan must contain exactly three closure baselines for three
stations. Unless the hidden diagnostic `--process-index` is supplied,
yi-phasedarray selects the geometrically shortest baseline as the phased pair;
with YAMAGU32, YAMAGU34, and HITACH32 this selects the approximately 110 m
YAMAGU32--YAMAGU34 baseline and leaves HITACH32 as the independent station.
The command then runs without further input:

1. synthesize YAMAGU66 and write the short-baseline diagnostics;
2. correlate YAMAGU32--HITACH32 and YAMAGU34--HITACH32;
3. correlate the requantized YAMAGU66 raw against HITACH32;
4. write `YAMAGU66_<TAG>_visibility_validation.npz`.

Long-baseline `.cor` products are retained below
`<output>/phased_validation/`. `--phased-validation-npz FILE` overrides the
NPZ destination. The NPZ step uses `python3` and NumPy; set `YI_PYTHON` to
another Python executable if needed. Explicit XML/CLI process lengths are
preserved for every baseline so all visibility arrays have identical sector
timestamps and integration boundaries.

Run yi-phasedarray with `--phased-diagnostics` on the YAMAGU32--YAMAGU34
process. That single pass now writes the two input ACFs, the short-baseline XCF,
and the phased ACF from exactly the FFTs used for synthesis. Use yi-corr for
the three independent long-baseline products. All `.cor` files must use the
same FFT, integration boundaries, observing frequency, and process window.

```bash
python3 tools/phased_visibility_validation.py \
  --y32-y34 YAMAGU32_YAMAGU34_TAG_phasedarray.cor \
  --y32-h YAMAGU32_HITACH32_TAG_yi-corr6.cor \
  --y34-h YAMAGU34_HITACH32_TAG_yi-corr6.cor \
  --y66-h YAMAGU66_HITACH32_TAG_yi-corr6.cor \
  --y32-acf YAMAGU32_YAMAGU32_TAG_phasedarray.cor \
  --y34-acf YAMAGU34_YAMAGU34_TAG_phasedarray.cor \
  --h-acf HITACH32_HITACH32_TAG_yi-corr6.cor \
  --y66-acf phased_validation/YAMAGU66_YAMAGU66_TAG_yi-corr6.cor \
  --y66-prequant-acf YAMAGU66_YAMAGU66_TAG_phasedarray.cor \
  --output YAMAGU66_TAG_visibility_validation.npz
```

Optional `--freq-min` and `--freq-max` select the IF-frequency range used for
summary coefficients without removing any stored channel. The NPZ retains the
raw complex XCFs and ACFs, normalized complex visibility coefficients,
amplitude and phase arrays, per-time and per-frequency Pearson coefficients,
YAMAGU32--YAMAGU34--HITACH32 closure phase, the weighted prediction for
YAMAGU66--HITACH32, its fitted complex scale, coherence, and normalized
residual. Reversed `.cor` baseline order is conjugated automatically.

#### NPZ の判定方法

archive を作ること自体は合格ではない。次の値を同じ RFI 除外帯域で解釈する。

| NPZ key | 良好な結果の意味 |
|---|---|
| `long_baseline_amplitude_pearson_all` | Y32-H と Y34-H の振幅変化が一致し、+1に近い |
| `long_baseline_amplitude_ratio_median` | 正規化後の2長基線振幅比。近接2局・同一 source なら概ね1 |
| `long_baseline_complex_coherence` | 2 component visibility の複素的な整合性。1に近いほどよい |
| `closure_phase_resultant_length` | closure phase の集中度。1に近いほど時間・周波数方向に安定 |
| `prediction_complex_coherence` | 実測 Y66-H と `w32*V32H+w34*V34H` の一致度。最重要で1に近いほどよい |
| `prediction_normalized_residual_coefficient` | complex scale を fit 後の予測残差。0に近いほどよい |
| `acf_y66_postquant_over_prequant` | 再量子化による channel 別 power 変化。滑らかで局所的破綻がないこと |

簡単な確認例は以下である。

```bash
python3 - <<PY
import numpy as np
z = np.load("YAMAGU66_<TAG>_visibility_validation.npz")
for k in ("long_baseline_amplitude_pearson_all",
          "long_baseline_complex_coherence",
          "prediction_complex_coherence",
          "prediction_normalized_residual_coefficient",
          "closure_phase_resultant_length"):
    print(k, z[k].item())
PY
```

全観測へ共通の固定合格閾値は設けない。source structure、S/N、RFI、band edge、量子化で
期待値が変わるためである。ただし phased station の主検証は
`prediction_complex_coherence` の上昇と `prediction_normalized_residual_coefficient` の低下であり、
単に Y32-Y34 の S/N が高い、Y66 の ACF peak が大きい、spectrum が自然に見える、という
どれか1つだけを成功判定にしてはならない。等感度・独立雑音・正しい同相合成なら、Y66-H の
fringe S/N は各単局-H より理想的に約 sqrt(2) 改善する。実測改善率は採用 weight、flag、
再量子化 loss、gain solution の補間誤差と大気変動を含めて評価する。

### In-band `.cor` splitting

XML `<stream><inband>N</inband></stream>` splits the already-correlated positive-frequency band into `N` `.cor` files. `N` must be a power of two. For a 512 MHz band and `<inband>4</inband>`, bins are written as `[0:128)`, `[128:256)`, `[256:384)`, and `[384:512)`.

Split files add `.chNbwBW` before `.cor`, for example `<ANT1>_<ANT2>_<TAG>_<LABEL>.ch1bw512.cor`. Each split `.cor` header uses the sub-band low frequency as observing frequency and the effective sampling speed corresponding to the sub-band bandwidth. No additional delay correction or bandwidth synthesis is applied.

### Quick-look fringe plots

`yi-corr` supports `--fringe <S>` to write quick-look products every `S` seconds. The implementation accumulates the already fringe-stopped XCF frequency spectrum, writes a spectrum plot/TSV, then performs a lightweight 1D inverse FFT across frequency to write a lag-fringe plot/TSV. This is intended for fast inspection, not a full 2D delay/rate fringe search.

Example:

```bash
yi-corr --sc scan.xml --raw ../raw --cor cor_out --fringe 60
```

For each interval, files are written under `<cor>/fringe_yicorr_ql/<schedule-basename>/<process-epoch>/` with names containing `_fringe_spectrum.tsv`, `_fringe_spectrum_amp.png`, `_fringe_lag.tsv`, and `_fringe_lag_amp.png`.

### メーザー・狭帯域線の周波数相関

```bash
yi-corr --sc maser.xml --raw raw --cor cor/maser --maser --fft 1048576 \
  --line-frequency-hz 6668227539.0625
```

`--maser`（`--spectral-line`）は、両局が実際に観測した共通RF帯域で自己相関と相互相関を積分する。各 `.cor` ファイルで、先頭を0とするビン `k` の周波数は `ヘッダーの観測周波数 + k × サンプリング周波数 / FFT点数` になる。1024 MS/s、1048576点FFTでは976.5625 Hz間隔となる。実測した周波数設定はXMLの `stream/frequency`、局別の `rotation`（Hz）、`sideband` に記入する。

局名に依存した周波数補正は廃止した。従来の `YI_ANT2_GRID_OFFSET` が非ゼロなら処理開始時にエラーを返す。メーザーモードではRF原点が共通グリッドの整数ビンに一致することも検査する。端数が残る場合は、実際の局設定を保ったまま、その周波数差を表現できるFFT長を選ぶ。以下に残した3.0.1・3.0.2のHITACH32の補正値は当時の比較記録である。

FFT前のフリンジ回転は `yi-corr` の全相関に共通する。`--line-frequency-hz` には狙う線の観測RFをHzで指定する。この値がFFT内の回転速度を決める。省略時は両局の共通帯域の中心を使う。出力の周波数軸はXMLの観測周波数設定で決まる。

G9.62（2025/302 07:00:00、山口32 m–日立32 m）のRAWを1048576点FFT、0.999424秒 × 5積分で再処理した。局別ビン補正をゼロにしたFFT後回転と比較すると、線の周辺（ビン69840–69889）の相互相関ピーク振幅は各積分で4.09–5.18倍になった。両局の自己相関ピークは5積分中4積分で同じビンに入り、残る1積分は隣接ビンだった。観測XMLは保存済みの相関ヘッダーと記録形式から復元し、地球姿勢パラメータには既定値を使用した。

### FRB・単発パルスの短時間相関

`--skip` で候補時刻に移動し、`--duration` でそこから処理する秒数、`--integration-frames` で1スペクトルに積分するFFTフレーム数を指定する。たとえば、XMLのskipが0、サンプリングが1024 MS/sの場合、次のコマンドはスキャン開始から12.345秒後の1 msを切り出し、各局の自己相関と基線の相互相関を1 µs間隔で出力する。

```bash
yi-corr --sc scan.xml --raw raw --cor cor/burst-01 \
  --skip 12.345 --duration 0.001 --fft 1024 --integration-frames 1
```

最短の時間分解能は `FFT長 / サンプリング周波数`、周波数分解能はその逆数で、この例では1 MHzになる。開始位置にはXMLとCLIのskipの合計を使う。スキャン末尾・入力末尾で区間を打ち切り、完全なFFTフレームを積分する。最終積分に残ったフレームは実際の積分時間で記録する。`--length` は従来どおりスキャン開始からの終了位置を指定する。同じ秒に複数の候補を処理するときは、候補ごとに `--cor` の出力先を分ける。

単発バーストの出力は各周波数チャネルでの到着時刻を保つ。分散で広がったFRBを扱うときは、対象帯域の到着時間差を含む長さで切り出す。周期が既知のパルサーでは、次のXML設定で複数周期を位相ビンごとに積分できる。

### Pulsar folding `.cor` output

XML `<stream><pulsar>...</pulsar></stream>` enables pulse-phase folding for `.cor` spectral products. The pulsar model belongs to the stream, while `<process>` continues to define the scan epoch, skip, length, source, and stations. The first implementation uses topocentric phase folding; barycentric correction is reserved for a future mode.

Example:

```xml
<stream>
  <label>yi-corr-pulsar</label>
  <frequency>+6600e+6</frequency>
  <fft>1024</fft>
  <output>1</output>
  <inband>4</inband>
  <pulsar>
    <epoch>2025/302 08:15:00</epoch>
    <period>0.0335028583</period>
    <pdot>0.0</pdot>
    <pddot>0.0</pddot>
    <bins>32</bins>
    <dm>0.0</dm>
    <dedisperse>false</dedisperse>
    <time-correction>topocentric</time-correction>
  </pulsar>
</stream>
```

`<epoch>` is the pulse phase-zero epoch. If omitted, the process epoch is used. `<period>` is seconds, `<pdot>` is s/s, `<pddot>` is s/s^2, and `<bins>` is the number of pulse phase bins. When `<dedisperse>true</dedisperse>` and `<dm>` is non-zero, each frequency bin is assigned to a pulse phase bin after applying the cold-plasma dispersion delay relative to the top of the processed band; ACF and XCF are then accumulated in that corrected pulse bin.

Pulse-bin output adds `.pbinNN` before `.cor`, for example `<ANT1>_<ANT2>_<TAG>_<LABEL>.pbin00.cor`. With `<inband>4</inband>`, names become `<ANT1>_<ANT2>_<TAG>_<LABEL>.ch1bw512.pbin00.cor`.

Folding uses the arrival time at each FFT midpoint, including the XML and CLI skip. Choose an FFT window shorter than the desired phase bin (`period / bins`). Each populated pulse bin records the start and end of the enclosing integration and its effective exposure in seconds. With dedispersion enabled, this exposure is the largest contributing frame count across the output channels times the FFT window duration.

Where:

- `TAG`: `YYYYDDDhhmmss` from process epoch (+ effective skip)
- `LABEL`: stream label from XML (`<stream><label>`), sanitized for file safety

For `yi-corr`, `--stdout` additionally saves the concise console output to
`./stdout/stdout_<START_TAG>_<NANOSECONDS>_<PID>.log`. Detailed information is
always saved in the ZIP `.info` file, with or without this flag.

## Key CLI options

Core:

- `--sc, --schedule <XML>`
- `--raw, --raw-directory <DIR>`
- `--cor, --cor-directory <DIR>` (required for `yi-corr`)

Signal/processing:

- `--fft <N>`
- `--sampling <MSPS>`
- `--obsfreq <MHz>`
- `--bin <BITS>`
- `--level ...`
- `--shuffle ...`
- `--sideband LSB|USB`
- `--coarse <s>` (default: `0.0`)
- `--delay <samples>`
- `--rate <Hz>`
- `--resdelay <samples>`
- `--resrate <Hz>`
- `--resacel <Hz/s>`
- `--rotation ...`
- `--skip <s>`
- `--length <s>`

Model diagnostics:

- `--model-diagnostics` (one correlation run plus model-only comparisons)
- `--model-sweep` (five unattended full-correlation runs)
- `--stdout` (also save concise console output under `./stdout/`; `.info` is automatic)

### Delay Compensation Model

`yi-corr` uses the same delay and fringe tracking for continuum, maser,
pulsar folding and FRB time windows, for both short and long baselines.

1. Integer-sample shift in time domain
2. Complex fringe rotation of the tracked voltage before the FFT
3. Fractional-sample phase correction in frequency domain

The fringe oscillator uses the frame midpoint for its carrier phase and the
change in modeled baseline delay across the frame for its rate. The other
station is the time and frequency reference. The rate is fitted at the center
of the common RF band or at the specified line frequency. A channel with RF
offset `Δf` from that reference retains approximately `Δf × delay_rate × FFT_duration`
cycles of phase change within the FFT. This limits the FFT duration for very wide
bands at large delay rates.

Per frame, total delay is evaluated at frame midpoint (`t_mid`) from geometric/clock/residual terms:

- `tau(t) = d + r*t + 0.5*a*t^2` (plus configured clock/residual terms)

Then it is split as:

- `n = round(tau * fs)` (integer samples)
- `eps = tau - n/fs` (fractional seconds)

This `round` split is intentional because it minimizes fractional residual:

- `eps` is always within about `[-0.5, +0.5]` sample
- Example: `12.983` samples is handled as `n=13`, `eps=-0.017` sample
- Example: `12.345` samples is handled as `n=12`, `eps=+0.345` sample

Fractional correction is applied as per-bin complex phase rotation:

- `X(f) <- X(f) * exp(-j*2*pi*f*eps)`

For packed quantized input (for example 2-bit/sample), integer sample shift corresponds to a bit offset conceptually:

- `bit_shift = n * bits_per_sample`
- For 2-bit sampling: `n=12` samples means `24` bits (`3` bytes)

Implementation note:

- The correlator decodes packed bits to samples first, then applies integer sample shift on decoded samples.
- This is equivalent to sample-aligned packed-bit shifting for delay compensation, while keeping the code path simple and robust.

#### 0.5-sample boundary problem fixed in `3.0.0`

`fx-corr 3.0.0` fixes a phase/delay-branch instability that appeared when the
post-read-align residual delay crossed a half-sample boundary.  This issue was
most visible in short integrations of YAMAGU32--YAMAGU34 validation data near
`t = 56 s` and again near `t = 166 s`: `fringe`/`frinZ` could jump from one
residual-delay branch to the adjacent branch by almost exactly one sample, and
`frinZ --search deep --add` could report a single-point phase excursion of
about 30 degrees.

The important point is that the half-sample itself was not uncorrected.  A
fractional delay of `+0.5 sample` or `-0.5 sample` is a valid phase slope and
can be corrected in the frequency domain.  The bug was caused by mixing three
conceptually different operations:

1. **read alignment**: moving the raw-file read start by a large integer number
   of samples, such as `2047` samples;
2. **frame-local integer delay shift**: splitting the remaining per-frame
   residual delay with `round(delay * fs)` and applying the integer part to the
   decoded FFT input window; and
3. **fractional phase correction**: applying the remaining sub-sample delay as
   a complex phase slope across FFT bins.

Before the fix, the sector reader recomputed the read-align integer delay for
each 1-second sector.  In addition, the sector-local residual delay was still
split into integer and fractional parts by
`split_delay_to_integer_and_fractional()`.  This looked safe because the usual
split is mathematically valid for a single frame:

```text
integer_samples = round(delay * fs)
fractional      = delay - integer_samples / fs
```

However, it creates a discontinuity at the `±0.5 sample` boundary when the
split is used inside a sector/integration path.  For example, with residual
correction on antenna 2:

```text
residual = +0.499999998 sample
  tau2 = -0.499999998 sample
  int2 =  0
  frac2 = -0.499999998 sample

residual = +0.500000008 sample
  tau2 = -0.500000008 sample
  int2 = -1
  frac2 = +0.499999992 sample
```

Thus two adjacent FFT frames only `1 us` apart could use different integer
sample branches.  When those frames were accumulated into the same 1-second,
2-second, or 4-second correlation sector, the sector contained a mixture of two
integer-delay conventions.  The result was a narrow phase disturbance at the
half-sample crossing.  In validation, this appeared as a branch hop such as:

```text
Res-Delay:  -1.28 sample branch  ->  -0.28 sample branch
```

A second problem occurred at the boundary between adjacent 1-second sectors.
The old sector read-align path recomputed the integer read offset independently
for each sector:

```text
sector_d_seek_samples = round(full_rel(t_sector_ref) * fs)
```

When `full_rel` crossed `N + 0.5` samples, the sector read offset changed from
`N` to `N + 1`.  This caused the sector-local residual branch to fold from
`+0.5 sample` to `-0.5 sample` even though the physical full relative delay was
continuous:

```text
old behavior:
  sector 6 end:   full_rel = 2047.501323 sample, residual = +0.501323 sample
  sector 7 start: full_rel = 2047.501323 sample, residual = -0.498677 sample
```

This was not a source or atmosphere effect; it was a bookkeeping artifact from
changing the raw read origin at a half-sample boundary.

The `3.0.0` correction makes the read-align and residual-delay paths stable:

1. **The process/window read-align integer delay is fixed.**
   `sector_d_seek_samples` is no longer recomputed from the middle of each
   sector.  The same `d_seek_samples` chosen at the process/window start is
   used for all sectors.  Consequently, the residual delay does not fold at
   sector boundaries:

   ```text
   new behavior:
     sector 6 end:   residual = +0.501323 sample
     sector 7 start: residual = +0.501323 sample
   ```

2. **The sector-local residual is not split again into an integer shift and a
   fractional part.**  In the sector read-aligned path, the residual correction
   is carried entirely by the XCF phase slope:

   ```text
   int1 = 0
   int2 = 0
   frac1 = tau1
   frac2 = tau2
   ```

   Therefore the same half-sample crossing becomes continuous:

   ```text
   residual = +0.499999998 sample -> int=(0,0), frac2=-0.499999998
   residual = +0.500000008 sample -> int=(0,0), frac2=-0.500000008
   residual = +0.501323111 sample -> int=(0,0), frac2=-0.501323111
   ```

3. **The XCF phase correction uses the residual fractional delay.**
   The large read-align delay is already represented by the decoded sample
   window.  Applying it again as a baseband phase slope decorrelates the XCF.
   After the integer sample shift, only the remaining sub-sample term is used:

   ```text
   phase_delay1 = frac1
   phase_delay2 = frac2
   ```

   The carrier/fringe phase may keep a continuous delay branch for phase origin
   bookkeeping, but the per-bin XCF phase slope must stay on the fractional
   residual left after integer delay tracking.

After these changes, validation over 200 seconds showed that both `fringe` and
`frinZ --search deep --add` stayed on the same residual-delay branch through the
previously problematic crossings.  Around the original `t = 56 s` crossing, for
example, the results changed from a one-sample branch hop to a stable branch:

```text
before:
  08:15:55  Res-Delay ~= -1.26 sample
  08:15:56  Res-Delay ~= -0.70 sample or -0.28 sample
  08:15:57  Res-Delay ~= -0.28 sample

after:
  08:15:54  Res-Delay ~= -1.28 sample
  08:15:56  Res-Delay ~= -1.31 sample
  08:15:58  Res-Delay ~= -1.31 sample
```

The practical rule for future GPU and CPU implementations is:

- Use raw read alignment only as a stable coarse alignment for the processing
  window.
- Do not update the raw read origin at every 1-second sector unless the output
  phase convention explicitly accounts for that change.
- Do not reintroduce a per-frame integer residual split in the sector
  read-aligned XCF path.
- Carry the time-varying residual delay with the frequency-domain phase slope.
- Treat `0.5 sample` as a diagnostic boundary: if a phase jump, delay-branch
  hop, or one-point amplitude anomaly occurs exactly there, first check integer
  delay branch bookkeeping before changing geometric or clock models.


### G9.62 Maser Validation and Station/Grid-Origin Correction in `3.0.1`

> Reassessment (2026-11-10): the station-specific offset described below is an
> empirical workaround; its interpretation as backend metadata is not established.
> Improved correlation after an integer shift alone does not identify a hardware
> frequency-origin convention. Delay and fringe-rotation handling must also be
> verified. The following sections retain the historical interpretation.

`fx-corr 3.0.1` adds and documents a station/backend frequency-grid-origin
correction that was identified during validation with the narrow-band G9.62
maser data observed on `2025/302 07:00:00`.

This validation was important because a continuum source and a narrow maser
line stress different parts of an FX correlator.  A continuum source has signal
over a broad range of FFT bins, so a one-bin frequency-grid error can be partly
hidden by fringe search over frequency and residual rate.  A maser line is
narrow in frequency; if two stations place the same spectral line in adjacent
FFT bins, the XCF product

```text
C12[k] = X1[k] * conj(X2[k])
```

does not multiply the two line peaks at the same `k`.  The correlation amplitude
then drops even if the geometric delay and fringe-rate model are otherwise
reasonable.  For this reason, the G9.62 maser was used as a sensitive diagnostic
for whether each station's real-FFT output was being mapped onto the `.cor` XML
frequency grid with the correct bin origin.

The schedule used for this test had:

```text
source        : G9.62
epoch         : 2025/302 07:00:00
sampling      : 1024 MHz
FFT           : 1048576
bandwidth     : 512 MHz
XML frequency : 6600 MHz
channel width : 1024 MHz / 1048576 = 0.0009765625 MHz/bin
```

Thus an output bin near `69865` corresponds to a baseband frequency near

```text
69865 * 0.0009765625 MHz = 68.2275390625 MHz
```

The essential test was not based on residual delay or residual fringe rate.  It
was based on ACF spectral-line placement.  For a real astronomical maser seen by
two stations with the same XML reference frequency, sideband, rotation, and
bandwidth, the line must appear in the same output frequency bin in the two ACF
spectra.  Therefore, the measured quantity was

```text
Delta k = k_station - k_reference
```

where `k_reference` was taken from YAMAGU32.

#### HITACH32 one-bin grid-origin offset

Before the `3.0.1` correction, G9.62 ACF peak measurements showed that
YAMAGU32 and HITACH32 did not place the maser in the same bin:

```text
YAMAGU32 yi-corr ACF:
  sector peaks     = 69865, 69865, 69865, 69865, 69866
  integrated peak  = 69865
  centroid         ~= 69864.999

HITACH32 yi-corr ACF before correction:
  sector peaks     = 69864, 69864, 69863, 69864, 69865
  integrated peak  = 69864
  centroid         ~= 69864.020
```

The difference was approximately

```text
Delta k = k_HITACH32 - k_YAMAGU32 ~= -1 bin
```

This was not caused by HITACH32 being antenna 2, nor by the antenna to which the
read-align residual delay was applied.  The baseline order was reversed so that
HITACH32 became antenna 1 and YAMAGU32 became antenna 2.  The same HITACH32
low-bin behavior remained.  This eliminated the hypothesis that the effect came
from `ant2`-specific read alignment, integer-delay correction, or XCF residual
delay handling.

The same dataset also contained a YAMAGU32--YAMAGU34 short-baseline pair.  These
two stations use the same ADS3000-style format and the same shuffle family
(`24,25,...`).  Without any station offset, their ACF peaks were aligned:

```text
YAMAGU32--YAMAGU34 yi-corr ACF:
  sector peaks = 69865/69865, 69865/69865, 69865/69865,
                 69865/69865, 69866/69866
```

This demonstrated that the general LSB handling, `.cor` writer, XML frequency
definition, and YAMAGU32/YAMAGU34 shuffle handling were not the origin of the
HITACH32 one-bin error.  The remaining interpretation was a station/backend
frequency-grid-origin convention difference for HITACH32.

`3.0.1` therefore introduces a station/backend grid-origin correction:

```text
frequency_grid_origin_offset_bins(HITACH32) = -1
```

In the implementation, the output XML-grid bin is mapped to the station raw FFT
bin as:

```text
raw_idx = out_idx - rotation_bins + station/grid offset convention
```

Operationally, for HITACH32 the `-1` setting shifts the HITACH32 spectral line
one output bin upward, aligning the G9.62 line with YAMAGU32.  This is not a
rotation-frequency correction.  In the G9.62 validation data, HITACH32 had
`rotation = 0 MHz`; therefore the effect cannot be explained by `round`, `floor`,
or `ceil` of a non-integer rotation frequency.  The correction is a
station/backend frequency-grid-origin convention correction.

After the correction, the ACF debug log showed the intended behavior:

```text
YAMAGU32:
  station_offset=0  env_offset=0  total_offset=0
  peak ~= 69865/69866

HITACH32:
  station_offset=-1 env_offset=0  total_offset=-1
  peak ~= 69865/69866
```

The correction also worked after reversing the baseline order.  HITACH32 was
aligned whether it appeared as antenna 1 or antenna 2.  This is the key reason
the correction is stored as a station/backend property rather than as an
`ant2` diagnostic offset.

#### Why this is not an arbitrary manual offset

The offset was introduced by the following reproducible decision procedure:

1. Use a narrow spectral-line source with a high-SNR ACF peak.
2. Process the same scan with identical XML frequency, sampling rate, FFT
   length, bandwidth, sideband, and rotation for the stations being compared.
3. Measure the ACF peak and/or centroid bin for a reference station.
4. Measure the ACF peak and/or centroid bin for the target station.
5. Reverse the baseline order and verify that the offset follows the station,
   not `ant1` or `ant2`.
6. Compare with a station pair that uses the same recorder/format convention
   and verify that no offset is needed there.
7. Apply the smallest integer grid-origin correction that removes the stable
   station-specific ACF bin difference.
8. Verify that XCF sector-by-sector peak amplitudes recover and that unrelated
   station pairs are not changed.

The correction is therefore not a fitted science parameter and is not derived
from fringe phase, residual delay, or residual rate.  It is a station/backend
frequency-index convention needed to map decoded real-FFT spectra onto the
common XML `.cor` frequency grid.

The correction should be treated like other station/backend metadata such as
bit level map, shuffle map, sideband, and clock delay.  For the validated G9.62
setup:

```text
YAMAGU32:
  frequency_grid_origin_offset_bins = 0

YAMAGU34:
  frequency_grid_origin_offset_bins = 0

HITACH32:
  frequency_grid_origin_offset_bins = -1
```

#### XCF recovery after the HITACH32 correction

Before the HITACH32 grid-origin correction, the G9.62 maser XCF amplitude was
strongly suppressed because the YAMAGU32 and HITACH32 line peaks were not
multiplied at the same FFT bin.  After applying the station correction, the
sector-by-sector XCF peak amplitudes became comparable to GICO3:

```text
sector 0: gico3 1.529e-05 / yi-corr 1.482e-05  -> 0.97
sector 1: gico3 1.470e-05 / yi-corr 1.327e-05  -> 0.90
sector 2: gico3 1.413e-05 / yi-corr 1.398e-05  -> 0.99
sector 3: gico3 1.518e-05 / yi-corr 1.426e-05  -> 0.94
sector 4: gico3 1.347e-05 / yi-corr 1.301e-05  -> 0.97
```

The sector-to-sector phase did not have to match GICO3 exactly because yi-corr
and GICO3 do not necessarily use identical delay-model conventions, phase
origins, or residual-rate definitions.  The important validation result was
that the line was placed in the correct frequency bin and the per-sector
coherent amplitude recovered to the GICO3 level.

#### YAMAGU32--YAMAGU34 amplitude issue was a clock-setting error

During the same validation, the YAMAGU32--YAMAGU34 short-baseline result initially
showed about a factor-of-two smaller yi-corr XCF amplitude than GICO3, even
though the ACF peak bins were aligned.  This was initially suspicious because it
looked like a possible decoder, normalization, or ACF/XCF accumulation problem.

The observed ratio was:

```text
YAMAGU32--YAMAGU34 frinZ result before clock correction:
  yi-corr Amp ~= 2393 %
  gico3 Amp after excluding 511--512 MHz edge feature ~= 4589 %
  ratio ~= 0.52
```

The ACF power of YAMAGU34 in yi-corr was also much smaller than expected.  A
word-aligned read-start trial did not change the YAMAGU34 ACF power, ruling out
the hypothesis that a non-word-aligned packed-bit read start was the cause.

The actual cause was that the YAMAGU34 clock delay had not been included in the
XML.  After adding the YAMAGU34 clock delay,

```text
YAMAGU34 clock delay = +1.720000e-6 s
YAMAGU34 clock rate  = 0
```

the YAMAGU34 ACF power increased from about `1.2e10--1.3e10` to about
`4.4e10--4.9e10`, and the XCF amplitude recovered:

```text
YAMAGU32--YAMAGU34 yi-corr after clock correction:
  Amp  = 4706.4 %
  SNR  = 2740.1
  freq = 68.2275391 MHz

YAMAGU32--YAMAGU34 gico3 with 511--512 MHz edge feature excluded:
  Amp  ~= 4589 %
  SNR  ~= 2675
  freq ~= 68.228516 MHz
```

Therefore, the YAMAGU32--YAMAGU34 factor-of-two amplitude problem was not a
yi-corr normalization bug.  It was a schedule/model configuration error: the
station clock term for YAMAGU34 was missing.  This is an important operational
lesson for future validation: if ACF bins are aligned but XCF amplitude is
suppressed, confirm station clock delay/rate before changing decoder or
normalization code.

#### Consequences for continuum and maser correlation

The G9.62 validation separated two classes of problems:

```text
HITACH32:
  problem  : maser line appeared about one FFT bin too low in yi-corr
  cause    : station/backend frequency-grid-origin convention
  solution : frequency_grid_origin_offset_bins = -1

YAMAGU34:
  problem  : short-baseline XCF amplitude was about half of GICO3
  cause    : missing station clock delay in XML
  solution : add YAMAGU34 clock delay = +1.72 us
```

With these corrections, yi-corr can process both continuum and narrow-band maser
data without ad hoc per-run bin offsets.  The remaining station-specific values
are not arbitrary science-tuning parameters; they are part of the instrumental
configuration needed to interpret the packed raw data and station clocks:

```text
YAMAGU32:
  clock delay/rate = 0 / 0
  grid-origin offset = 0

YAMAGU34:
  clock delay/rate = +1.72e-6 / 0
  grid-origin offset = 0

HITACH32:
  clock delay/rate from XML schedule
  grid-origin offset = -1
```

For continuum sources, a one-bin grid-origin error may be less obvious because
the signal is broadband.  For narrow maser lines, the same error is immediately
visible as ACF bin disagreement and XCF amplitude loss.  The maser validation
therefore provides a stricter test of the frequency-grid convention than a
continuum-only validation.

The practical validation rule after `3.0.1` is:

- ACF line peaks should agree between stations that observe the same RF band.
- Reversing baseline order must not move a station-specific ACF offset to the
  other antenna.
- Same-format station pairs, such as YAMAGU32--YAMAGU34, should not need the
  HITACH32 grid-origin correction.
- XCF sector peak amplitudes should be compared sector-by-sector before drawing
  conclusions from an integrated spectrum, because different correlators may
  use different phase origins or residual-rate conventions.
- Missing or wrong station clock terms can mimic a correlator amplitude bug,
  especially for high-SNR narrow-band maser data.

For future GPU implementation, this result means that the GPU pipeline must not
hard-code a single universal FFT-bin origin for all backends.  The station or
backend metadata must include the same frequency-grid-origin convention used by
the CPU reference implementation.  The CPU implementation in `3.0.1` is
therefore the reference for both the signal-processing order and the validated
station/backend convention.


### G9.62 Maser Validation, Station/Grid-Origin Correction, and Clock-Delay Lessons in `3.0.1`

`fx-corr 3.0.1` was produced after a focused validation campaign using the
G9.62 maser data observed on `2025/302 07:00:00`.  The purpose of this campaign
was not only to increase the SNR of one data set, but to identify which
remaining discrepancies between `yi-corr` and GICO3 were caused by real
instrumental metadata and which were caused by correlator implementation bugs.
This distinction is essential for using `yi-corr` as the CPU reference
implementation for the future GPU correlator: the GPU version must inherit
station/backend conventions and clock metadata, but it must not inherit
ad-hoc, data-set-specific tuning values.

The investigation separated two independent issues:

```text
1. HITACH32 placed the G9.62 maser line about one FFT bin lower than YAMAGU32
   in yi-corr, even though both stations used the same RF/grid definition.

2. YAMAGU32--YAMAGU34 initially showed about a factor-of-two lower yi-corr
   XCF amplitude than GICO3, even though their ACF line bins were aligned.
```

The first issue was solved by introducing a station/backend frequency-grid-origin
correction for HITACH32.  The second was solved by adding the missing YAMAGU34
clock delay to the XML schedule.  These are both instrumental/model parameters,
not arbitrary science-fitting knobs.

#### Why the G9.62 maser is a stricter test than a continuum source

Continuum and maser sources stress different parts of an FX correlator.  A
continuum source has signal over many FFT bins.  If one station's spectrum is
mis-registered by one bin, broadband fringe search can still find a strong
solution, especially when the search allows residual frequency/rate and when the
bandpass has broad structure.  A narrow maser line is much less forgiving.  If
station 1 puts the line at bin `k` and station 2 puts the same line at `k-1`,
then the XCF product at a fixed output bin

```text
C12[k] = X1[k] * conj(X2[k])
```

multiplies the peak of one station by the wing/noise of the other station.  The
ACF spectra may each show a strong maser line, but the XCF amplitude is reduced
because the two line peaks are not multiplied at the same frequency index.  This
made G9.62 a sensitive diagnostic for the correctness of:

- packed raw decoding;
- station-specific shuffle and level maps;
- LSB-to-USB normalization;
- real-FFT positive-frequency indexing;
- rotation/bin shifting onto the XML grid;
- `.cor` output-bin convention;
- station/backend-specific frequency-grid origin.

The validation scan used:

```text
source        : G9.62
process epoch : 2025/302 07:00:00
sampling      : 1024 MHz
FFT length    : 1048576
bandwidth     : 512 MHz
XML frequency : 6600 MHz
sideband      : LSB
rotation      : 0 MHz for the G9.62 YAMAGU32/HITACH32/YAMAGU34 tests
```

The spectral channel width was therefore:

```text
df = fs / FFT
   = 1024 MHz / 1048576
   = 0.0009765625 MHz/bin
   = 0.9765625 kHz/bin
```

The observed maser line near output bin `69865` corresponds to a baseband
frequency of approximately

```text
69865 * 0.0009765625 MHz = 68.2275390625 MHz.
```

This frequency is the one reported by `frinZ` near `+68.2275391 MHz` or
`+68.2285156 MHz`, depending on the exact peak-bin/parabolic-search result.

#### What was measured: ACF line placement, not residual fringe phase

The HITACH32 correction was not derived from the XCF phase, residual delay, or
residual fringe rate.  The primary measurement was the position of the maser
line in each station's ACF spectrum.  This was deliberate: ACF line placement is
insensitive to baseline phase conventions and to the particular fringe-search
reference used by `frinZ` or GICO3.  If two stations observe the same RF band and
are mapped onto the same XML `.cor` grid, the same astronomical line must appear
at the same ACF output bin.

For a station `S`, define a measured line location from the ACF spectrum:

```text
k_S = peak or centroid bin of the G9.62 maser line in ACF(S,S)
```

and compare it to the reference station YAMAGU32:

```text
Delta k_S = k_S - k_YAMAGU32.
```

For the G9.62 validation, `Delta k` was stable at approximately `-1 bin` for
HITACH32 before correction.  That is the calculation that motivated the
station/backend grid-origin correction.  It is not a delay calculation.  It is
not computed from baseline geometry.  It is a frequency-index convention check.

#### Initial symptom: HITACH32 was approximately one bin lower

Before the `3.0.1` correction, yi-corr placed the HITACH32 maser line about one
bin lower than YAMAGU32 in the same G9.62 scan.  A representative ACF comparison
was:

```text
YAMAGU32 yi-corr ACF:
  sector peaks     = 69865, 69865, 69865, 69865, 69866
  integrated peak  = 69865
  centroid         ~= 69864.999

HITACH32 yi-corr ACF before correction:
  sector peaks     = 69864, 69864, 69863, 69864, 69865
  integrated peak  = 69864
  centroid         ~= 69864.020
```

Thus:

```text
Delta k_HITACH32 ~= 69864.020 - 69864.999 ~= -0.98 bin.
```

GICO3 did not show the same yi-corr low-bin placement for HITACH32.  In the
GICO3 ACF, the HITACH32 maser centroid was around `69865.38`, i.e. on the same
side as the YAMAGU32 maser line.  The problem was therefore not that HITACH32
really observed a different sky frequency.  The problem was how yi-corr mapped
HITACH32's decoded real-FFT bins onto the output XML grid.

#### Eliminated explanations

The following possible explanations were tested and rejected during the
investigation.

1. **It was not caused by the antenna-2 path.**

   The baseline was reversed so that HITACH32 became antenna 1 and YAMAGU32
   became antenna 2.  Without the station correction, the low-bin behavior still
   followed HITACH32.  Therefore the effect was not caused by applying the
   residual delay to antenna 2, by `ant2` read alignment, or by an `ant2` XCF
   accumulation path.

2. **It was not a global LSB or `.cor` writer problem.**

   The same G9.62 data included a YAMAGU32--YAMAGU34 pair.  Both stations used
   the same ADS3000-style format and the same shuffle family (`24,25,...`).
   Without any station grid-origin offset, their ACF peaks were aligned:

   ```text
   YAMAGU32--YAMAGU34 yi-corr ACF:
     sector peaks = 69865/69865, 69865/69865, 69865/69865,
                    69865/69865, 69866/69866
   ```

   Therefore the general LSB-to-USB normalization, `.cor` output indexing,
   YAMAGU32/YAMAGU34 shuffle handling, and XML frequency definition were not
   globally wrong.

3. **It was not a non-integer rotation-rounding problem.**

   In the G9.62 validation used for the HITACH32 decision, the station rotation
   was `0 MHz`.  Therefore `round`, `floor`, or `ceil` of
   `rotation_hz / df` cannot explain the one-bin offset.  The correction is not
   a hidden rotation correction.

4. **It was not solved by bit-level or parity trials.**

   Several diagnostic trials changed parity/bit interpretation or applied
   one-off XCF bin offsets.  These were useful for identifying the direction of
   the mismatch, but they were not acceptable as final explanations.  The final
   correction had to follow the station/backend, not the baseline order or an
   environment variable.

5. **It was not a `[0, FFT/2)` versus `(0, FFT/2]` global convention error.**

   A global endpoint convention error would affect the same-format
   YAMAGU32--YAMAGU34 pair and other validation data.  Instead, the offset was
   tied to HITACH32's backend/format convention.

#### Meaning of `frequency_grid_origin_offset_bins = -1`

`frequency_grid_origin_offset_bins` is a station/backend metadata value used
when placing a station's real-FFT spectrum onto the common XML output grid.  It
is conceptually separate from:

- observing RF;
- XML `<frequency>`;
- sideband;
- rotation frequency;
- geometric delay;
- clock delay;
- residual fringe rate.

For a normal station with no extra grid-origin correction, the output-grid index
is mapped to the raw FFT index approximately as:

```text
raw_idx = out_idx - rotation_bins
```

With a station/backend grid-origin correction, the mapping is effectively:

```text
raw_idx = out_idx - rotation_bins + frequency_grid_origin_offset_bins
```

For HITACH32:

```text
frequency_grid_origin_offset_bins = -1
```

so the mapping becomes:

```text
raw_idx = out_idx - rotation_bins - 1.
```

Operationally, this means that a raw HITACH32 spectral feature that previously
appeared one output bin too low is placed one output bin higher on the XML grid.
For the G9.62 line, this moved HITACH32 from the `69864/69863` side to the
`69865/69866` side, matching YAMAGU32.

The sign is easy to misunderstand.  The stored value is `-1`, but the visible
line in the output spectrum moves toward a larger output-bin number because the
output bin now reads the raw spectrum from one bin lower:

```text
extra = -1  ->  raw_idx = out_idx - 1
             ->  raw peak at 69864 appears at output bin 69865
```

#### Why this is not an arbitrary manual offset

The correction was introduced by a reproducible decision procedure:

1. Use a high-SNR narrow spectral-line source.
2. Process the same scan with identical XML frequency, sampling rate, FFT
   length, bandwidth, sideband, and rotation for the stations being compared.
3. Measure ACF peak and centroid bins for a reference station.
4. Measure ACF peak and centroid bins for the target station.
5. Reverse the baseline order and verify that the offset follows the station,
   not `ant1` or `ant2`.
6. Compare with a same-format station pair and verify that no offset is needed
   there.
7. Apply the smallest integer grid-origin correction that removes the stable
   station-specific ACF bin difference.
8. Verify that XCF sector-by-sector peak amplitudes recover.
9. Verify that unrelated stations are unchanged.

The result for the validated G9.62 setup is:

```text
YAMAGU32:
  frequency_grid_origin_offset_bins = 0

YAMAGU34:
  frequency_grid_origin_offset_bins = 0

HITACH32:
  frequency_grid_origin_offset_bins = -1
```

This is the same type of information as a station's bit-level map, shuffle map,
sideband convention, or clock model.  It should be treated as instrumental
metadata, not as a free parameter adjusted to maximize a science result.

#### Debug logging in `3.0.1`

`3.0.1` prints the station/backend offset explicitly in ACF peak debug output.
For HITACH32, a typical log line has:

```text
[acfpeakdbg] ... ant=HITACH32 ... station_offset=-1 env_offset=0 total_offset=-1 peak=69865 ...
```

For YAMAGU32 and YAMAGU34, the corresponding fields are:

```text
station_offset=0 env_offset=0 total_offset=0
```

The three fields have different meanings:

```text
station_offset : built-in station/backend correction
                 e.g. HITACH32 = -1

env_offset     : optional diagnostic offset from environment variables
                 used only for experiments, not for normal processing

total_offset   : station_offset + env_offset
                 the actual offset applied in the FFT-to-XML-grid mapping
```

Normal validation and production processing should use `env_offset=0`.  If a
non-zero environment offset is used in a diagnostic run, it should be reported
explicitly and not mixed with production validation products.

#### XCF recovery after the HITACH32 correction

After applying the HITACH32 station correction, the per-sector G9.62 XCF peak
amplitudes became comparable to GICO3:

```text
sector 0: gico3 1.529e-05 / yi-corr 1.482e-05  -> 0.97
sector 1: gico3 1.470e-05 / yi-corr 1.327e-05  -> 0.90
sector 2: gico3 1.413e-05 / yi-corr 1.398e-05  -> 0.99
sector 3: gico3 1.518e-05 / yi-corr 1.426e-05  -> 0.94
sector 4: gico3 1.347e-05 / yi-corr 1.301e-05  -> 0.97
```

This is the key validation result.  The sector-to-sector phase difference
between yi-corr and GICO3 did not have to be identical because the two programs
may use different delay-model details, phase origins, and residual-rate
conventions.  The important result is that the same narrow spectral line is now
placed in the same bin and the per-sector coherent amplitude is restored to the
GICO3 level.

When checking this, compare per-sector peaks before interpreting a fully
integrated spectrum.  If two correlators have different residual phase/rate
conventions, the integrated spectrum can differ even when each individual sector
has the correct amplitude.  Sector-by-sector XCF comparison is therefore a more
direct diagnostic for frequency-grid alignment.

#### YAMAGU32--YAMAGU34 amplitude issue: missing YAMAGU34 clock delay

The YAMAGU32--YAMAGU34 short-baseline test initially appeared to reveal another
correlator amplitude problem.  The ACF bins were aligned, but yi-corr's XCF
amplitude was about half of GICO3:

```text
YAMAGU32--YAMAGU34, before clock correction:
  yi-corr Amp ~= 2392.7 %
  yi-corr SNR ~= 1394.9

GICO3, after excluding the 511--512 MHz edge feature:
  Amp ~= 4589.3 %
  SNR ~= 2675.5
```

This ratio was close to the square-root of the YAMAGU34 ACF power discrepancy,
which made the problem look like a possible decoder or normalization bug.  A
trial that forced read alignment to a 32-bit word boundary changed the input
start but did not change the YAMAGU34 ACF power.  This ruled out the hypothesis
that a non-word-aligned packed-bit read start was the cause.

The actual cause was simpler and more important operationally: the YAMAGU34
clock delay had not been included in the XML schedule.  After adding:

```text
YAMAGU34 clock delay = +1.720000e-6 s
YAMAGU34 clock rate  = 0
```

the read-align delay for the YAMAGU32--YAMAGU34 scan changed from about
`234.9 samples` to about `1996.2 samples`, and the XCF amplitude recovered:

```text
YAMAGU32--YAMAGU34, after YAMAGU34 clock correction:
  yi-corr Amp  = 4706.4 %
  yi-corr SNR  = 2740.1
  freq         = +68.2275391 MHz
  residual rate ~= +0.013650 Hz
```

The YAMAGU34 ACF debug power also increased strongly:

```text
before clock correction:
  YAMAGU34 ACF debug power ~= 1.2e10--1.3e10

after clock correction:
  YAMAGU34 ACF debug power ~= 4.4e10--4.9e10
```

The lesson is that a missing station clock term can mimic a correlator
normalization or decoder problem, especially for a high-SNR narrow-band maser.
If ACF line bins are aligned but XCF amplitude is unexpectedly low, station
clock delay/rate should be checked before changing decode, normalization, or
FFT-grid code.

#### Why the 511--512 MHz GICO3 feature was excluded in the YAMAGU32--YAMAGU34 comparison

In the YAMAGU32--YAMAGU34 GICO3 output, an extremely strong feature near the
Nyquist edge (`~511.999 MHz`) could be selected by an unconstrained frequency
search.  This feature is not the G9.62 maser line at `~68.228 MHz`.  Therefore,
for the maser comparison the GICO3 search was repeated with the edge region
masked:

```text
frinZ --in cor/YAMAGU32_YAMAGU34_2025302070000_gico3.cor \
      --plot --fre --search deep --rfi 511,512
```

After this mask, GICO3 selected the same maser-frequency region as yi-corr.  The
comparison of the YAMAGU32--YAMAGU34 amplitude should use this RFI/edge-masked
GICO3 result, not the unmasked `511.999 MHz` solution.

#### Final operational interpretation after `3.0.1`

The G9.62 investigation supports the following operational interpretation:

```text
YAMAGU32:
  clock delay/rate from XML, usually 0/0 for the tested schedule
  frequency_grid_origin_offset_bins = 0

YAMAGU34:
  clock delay/rate must include the measured station clock term
  validated value in this test: +1.720000e-6 s / 0
  frequency_grid_origin_offset_bins = 0

HITACH32:
  clock delay/rate from XML schedule
  frequency_grid_origin_offset_bins = -1
```

With these values, `yi-corr` can process both continuum and narrow-band maser
scans without per-run hand-tuned bin offsets.  The remaining non-zero values are
station/backend or station-clock metadata.  They should be documented in the
schedule/configuration layer and carried into the GPU implementation.

#### Recommended validation checklist for future scans

For each new station/backend/channel combination, especially before using the
GPU correlator for science processing, run the following checks.

1. **ACF line placement**

   For a narrow maser or injected tone, compare ACF peak/centroid bins between
   stations.  A stable integer-bin difference that follows a station after
   baseline reversal indicates a station/backend grid-origin convention.

2. **Baseline reversal**

   Reverse station order in the XML process.  A real station/backend offset
   follows the station.  An `ant1`/`ant2` implementation bug follows the antenna
   index.

3. **Same-format control pair**

   Compare two stations with the same recorder/format convention.  If the
   same-format pair is aligned without correction, do not introduce a global
   offset.

4. **XCF sector amplitude**

   Compare XCF peak amplitude sector-by-sector before comparing fully integrated
   spectra.  Phase/rate convention differences can affect integrated products
   even when per-sector amplitudes are correct.

5. **Clock delay/rate sanity check**

   Confirm XML `<clock>` values and clock epochs.  A missing clock delay can
   suppress XCF amplitude while leaving ACF line bins apparently reasonable.

6. **RFI and edge-bin masking**

   Ensure the frequency-search tool is selecting the intended astronomical line,
   not a Nyquist-edge or band-edge artifact.

7. **No environment offsets in production**

   Environment variables that alter grid offsets are useful diagnostics, but
   final validation products should use station/backend metadata with
   `env_offset=0`.

#### Implications for the GPU correlator

The GPU implementation should not assume that all stations share a universal
FFT-bin origin after real FFT.  The CPU implementation in `3.0.1` defines the
reference behavior:

- decode packed raw samples using the station's level and shuffle map;
- normalize sideband using absolute sample parity;
- FFT real-valued samples;
- shift spectra onto the XML grid using rotation plus station/backend
  grid-origin metadata;
- apply XCF phase correction on the same frequency grid used for accumulation;
- use station clock delay/rate from XML rather than substituting empirical
  post-correlation offsets.

For GPU development, `frequency_grid_origin_offset_bins` should be part of the
same metadata bundle as shuffle, level map, sideband, and clock terms.  It
should be applied before or during the GPU-side FFT-to-grid gather/scatter step,
not as a later science-product correction.  The G9.62 maser test should remain a
regression test because it can reveal one-bin mapping mistakes that continuum
validation may not expose.

### Geometric Delay / Rate / Accel and Doppler Tracking

Geometric terms are computed from:

- antenna ECEF coordinates (`<station><pos-x/pos-y/pos-z>`)
- source RA/Dec
- epoch (MJD)
- Earth rotation (sidereal-time rotation via ERFA)

In other words, geometric delay/rate/accel include Earth-rotation-driven fringe-rate (geometric Doppler tracking term).

Conceptually:

- `tau_geom = -((b2 - b1) · s) / c`
- `rate_geom` and `accel_geom` are time derivatives of `tau_geom`

Important behavior:

- If both antennas are set to the same coordinates (including both `[0, 0, 0]`), baseline vector is zero.
- Then geometric delay/rate/accel become approximately zero, so geometric Doppler tracking is effectively disabled.
- Clock/rate/rotation/user terms are still applied independently; only the geometric component is removed.

Note:

- If station coordinates are omitted in XML, built-in defaults are used (not zero), so geometric tracking remains enabled.

#### 見かけ上 0.05 Hz の固定 residual rate が合った理由

YAMAGU32/USUDA64 の検証では、fringe search の residual fringe rate として約 `-0.05 Hz` が繰り返し現れた。この値は経験的な補正値として導入したものではなく、GICO3 に合わせるための固定オフセットでもない。相関器の幾何学的遅延モデルに物理項が不足していることを示す診断値だった。

観測された residual delay は時間に対してほぼ直線的に変化していた。例えば、その傾きが

```text
-0.0064 sample/s
```

程度であれば、`fs = 1024 MHz`、`f_obs = 8192 MHz` では

```text
residual_rate_hz = delay_slope_sample_per_s * (f_obs / fs)
                 = -0.0064 * (8192 / 1024)
                 = -0.0512 Hz
```

となる。つまり `0.05 Hz` は、相関器が出力した複素スペクトルに残っていた一次の delay-rate 成分を観測周波数で表したものに相当する。`frinZ` 固有の効果ではない。`frinZ` は書き出された複素スペクトルを fringe search しているだけで、アンテナ座標、天体座標、時刻モデルは参照しない。

不足していたモデル項は、天体方向に沿った地球の太陽系重心速度による一次補正である。ただし、この補正を絶対 read-align delay にそのまま掛けると、短い scan でも 100 sample 以上の定数 delay shift を生む。そこで CPU 基準実装では、process epoch を基準にした differential correction として扱う。

```text
tau_bary(t) = tau_geocentric(t) * (1 - V_earth(t) . s / c)
tau_model(t) = tau_geocentric(t_ref) + (tau_bary(t) - tau_bary(t_ref))
```

ここで `V_earth` は ERFA `eraEpv00` から得る地球速度、`s` は天体方向単位ベクトル、`c` は光速、`t_ref` は process epoch である。この形にすると、raw read-align を決める絶対 delay の基準を不要に動かさず、地球速度に由来する rate/accel 成分だけを fringe tracking に入れられる。この観測では、この物理的に計算される differential term により、モデル上の rate が約 `0.05 Hz` 分だけ動き、残っていた residual rate の主成分を説明できた。

短時間の scan ではこの補正量がほぼ一定に見えるため、`0.05 Hz` の固定値が合ったように見える。しかし実際には固定値ではなく、観測 epoch と天体方向に依存する地球速度ベクトルから決まる量である。GPU 相関器では `0.05 Hz` を hard-code してはいけない。CPU 基準実装と同じく、地球自転による fringe rate、clock delay/rate、地球速度の一次補正をモデルとして持つ必要がある。

### XML Frequency, Rotation, Sideband, Clock, and Baseline Semantics

Several GICO3-compatibility details are more fundamental than Hermitian
completion. These rules define the frequency and time reference before FFT
spectra are formed.

#### XML `<frequency>` is the correlation reference

The stream `<frequency>` is the output/correlation reference frequency. It is
not replaced by each station sampled-band edge. All spectra are shifted onto
this XML frequency grid before `.cor` output is written.

For each antenna:

```text
data_low_mhz = xml_frequency_mhz + rotation_hz / 1e6
xml_grid_low_mhz = data_low_mhz - rotation_hz / 1e6
                 = xml_frequency_mhz
```

Example:

```text
YAMAGU32: frequency=8192 MHz, rotation=0 MHz
  data band: 8192..8704 MHz
  XML grid:  8192..8704 MHz

USUDA64:  frequency=8192 MHz, rotation=-112 MHz
  data band: 8080..8592 MHz
  XML grid after rotation: 8192..8704 MHz
```

This means `<rotation>` describes how the sampled band is moved onto the XML
frequency grid. In normal `<rotation>` mode, XCF integration uses only XML-grid
bins where both antennas have real observed signal after the shift. The `.cor`
header observing frequency remains the XML `<frequency>` value.

`<rotation2>` opts into image-band correlation for validation. When present in
a station `<special>` block, its value sets that station's rotation. For the
station fringe-rotated by `yi-corr`, image bins are read from the negative
frequencies of the complex FFT. A real FFT supplies image bins by Hermitian
symmetry.

#### Rotation has two roles

Rotation affects both:

1. frequency placement of the sampled spectrum
2. fringe/phase tracking associated with that frequency move

For station `i` the offset from the common RF origin is split as follows.

```text
df = sampling_rate / fft
bins[i] = round(offset_hz[i] / df)
residual_hz[i] = offset_hz[i] - bins[i] * df
```

The sample oscillator mixes each residual onto the common grid before the FFT.
The integer shift maps FFT bins and contributes a phase set by the frame's
reference sample. The station clock model continues to determine sample delays.
Synthesis reverses the frequency shift for the selected recording format. For
an offset of `112 MHz` and `df=0.125 MHz` the residual is zero.

#### All internal correlation is USB-normalized

The correlator normalizes inputs into the USB domain before correlation.

- XML/CLI `sideband=USB`: no conversion
- XML/CLI `sideband=LSB`: apply LSB-to-USB conversion
- omitted sideband defaults to USB

For real sample streams, LSB-to-USB conversion is implemented as alternating
sample sign inversion:

```text
x_usb[n] = (-1)^n x_lsb[n]
```

The parity `n` is based on the absolute raw sample index, not on the local
index inside each FFT frame. This matters when a scan starts at a nonzero sample
or after read alignment.

#### Shuffle default and station-specific shuffle

The default shuffle map is reverse bit order:

```text
31,30,29,28,27,26,25,24,23,22,21,20,19,18,17,16,
15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0
```

XML `<shuffle key="...">` overrides this per station. The display order follows
GICO3-style external bit numbering, while the decoder converts it to the
internal LSB-first word layout used by the packed raw reader.

#### Clock epoch is the delay reference epoch

For XML clocks:

```xml
<clock key="U"><epoch>2026/026 02:56:00</epoch><delay>1.0</delay><rate>0</rate></clock>
```

`delay` is interpreted at that clock `<epoch>`. If the process epoch differs,
clock delay is propagated to the process epoch using clock rate:

```text
clock_delay_at_process = delay_at_clock_epoch
                       + clock_rate * (process_epoch - clock_epoch)
```

The baseline-relative clock term is then:

```text
clock_relative_delay = clock2_delay - clock1_delay
clock_relative_rate  = clock2_rate  - clock1_rate
```


#### Earth orientation and delay-model reference

For schedule XML runs, Earth-orientation and delay-model reference parameters
come from the XML schedule. CLI values are only fallbacks for non-XML direct
runs. Add these optional top-level nodes under `<schedule>` when EOP values are
known:

```xml
<eop><dut1>0.0</dut1><tt-utc>69.184</tt-utc><xp>0.0</xp><yp>0.0</yp></eop>
<delay-model><time-offset>0.0</time-offset></delay-model>
```

If omitted, yi-corr uses DUT1=0, TT-UTC=69.184, xp=0, yp=0, and
time-offset=0.0 s; no empirical GICO3-matching delay offset is applied by default.

#### EOP file operation plan

For detection-oriented VLBI correlation, EOP is an a priori model: it only has
to keep the signal inside the delay/rate search window and avoid decorrelation
over the requested coherent integration time. It is not the final geodetic EOP
solution. A higher-quality EOP model improves long integrations and reduces the
load on fringe fitting, but yi-corr should still be able to run in an approximate
mode when the purpose is first detection.

The preferred precise/operational EOP source is IERS rapid/standard
`finals2000A.data`:

```text
https://data.iers.org/products/eop/rapid/standard/finals2000A.data
```

Downloaded EOP tables are time-dependent input data, not Rust source files. Do
not place `finals2000A.data` under `src/`; `src/eop.rs` should contain only the
parser, interpolation, cache-selection, and optional-update logic. A practical
local layout is:

```text
data/eop/finals2000A.data                  # current local default
data/eop/archive/finals2000A-YYYYMMDD.data # downloaded snapshots
```

Old snapshots are important because they preserve the exact Bulletin A prediction
state used by an earlier correlation run. Automatic network access, if
implemented, must be opt-in only, for example with `YI_EOP_AUTO_DOWNLOAD=1`, and
must not silently replace the EOP used for a run. The run log should record the
EOP file path, snapshot name or timestamp, selected MJD rows, interpolated
DUT1/xp/yp values, TT-UTC, and whether Bulletin A prediction or Bulletin B final
values were used.

Implemented EOP modes:

```text
YI_EOP_MODE=auto    use XML/file EOP when available; otherwise run approximate + warning
YI_EOP_MODE=strict  require XML/file EOP; fail if unavailable or outside table range
YI_EOP_MODE=none    force approximate EOP: DUT1=0, xp=0, yp=0, TT-UTC from fallback
```

Implemented precedence:

```text
1. XML <eop> explicit values, when present
2. XML <eop file="..."> or YI_EOP_FILE, interpolated from finals2000A.data
3. data/eop/finals2000A.data, when present
4. CLI fallback values --dut1, --tt-utc, --xp, --yp
5. Environment overrides YI_DUT1_S, YI_TT_UTC_S, YI_XP_ARCSEC, YI_YP_ARCSEC
6. Approximate EOP only when YI_EOP_MODE=auto/none allows it
```

For `finals2000A.data`, use Bulletin B values when available for past dates and
fall back to Bulletin A rapid/predicted values for recent or future dates. In
first-detection workflows, missing or stale EOP should be a logged warning rather
than a hard error unless strict mode is selected.

#### Source coordinates: J2000 header vs delay-model coordinates

Source RA/Dec in XML are treated as J2000 catalog coordinates. The `.cor`
header keeps these original J2000 values so downstream tools report the same
catalog position as GICO3/frinZ.

For geometric delay tracking, the default coordinate transform uses PNM06A
and GAST at the observation epoch with the configured Earth orientation
parameters.

### Geometric-model diagnostics and unattended sweep

PNM06A+GAST (`pnm-gast`), the first-order `vlbi-minus` delay model and nominal
troposphere are the defaults for both short and long baselines. Nominal
troposphere requires a source position and Earth-surface station coordinates.
Supplied weather, zenith delays or an explicit troposphere setting take priority.
Remove `--vlbi` from existing commands. For controlled comparisons,
`YI_SOURCE_VECTOR_MODE` and `YI_GEOM_DELAY_MODE` select alternative geometric
models.

```bash
env -u YI_SOURCE_VECTOR_MODE -u YI_GEOM_DELAY_MODE yi-corr --sc test.xml --raw ../raw --cor cor_default --cpu 15 --stdout
YI_SOURCE_VECTOR_MODE=mean-gast YI_GEOM_DELAY_MODE=anchored yi-corr --sc test.xml --raw ../raw --cor cor_anchored --cpu 15 --stdout --model-diagnostics
```

Repeat for the 110 m and 870 km datasets using their respective schedules.
Compare amplitude, residual delay/rate, and unwrapped phase with independently
fitted rate/acceleration for each result. The active sweep case uses the
caller's model settings. The other cases select their models explicitly.


`--model-diagnostics` diagnoses a curved residual delay or fringe phase without
changing the correlation numerics. It performs the requested correlation once;
the raw reads and FFT are therefore not repeated for each model variant. For a
schedule-driven run, use for example:

```bash
target/release/yi-corr \
  --sc observation.xml \
  --raw raw \
  --cor cor \
  --model-diagnostics \
  --stdout
```

The compressed `.info` file contains detailed `geom-diag` records and up to five exact
frame-midpoint checkpoints: start, one quarter, midpoint, three quarters, and
end. The checkpoints report:

`scan_elapsed_s=0` is always the first data time of the selected process
window. A frame midpoint is only the instant at which the continuously varying
delay is evaluated; it is not a replacement phase origin. The TSV therefore
records data time and model-evaluation time separately when a nonzero
`model_time_offset` is in use.

- UTC/MJD, process skip, model-time offset, FFT-frame midpoint, sampling rate,
  XML reference frequency, and actual fringe-stop carrier frequency;
- J2000 source coordinates, active source-vector/delay modes, EOP values,
  station ECEF coordinates, and the directed `ant2 - ant1` baseline;
- raw and process-epoch clock delay/rate/accel/jerk/snap coefficients;
- geometric, relative-clock, coarse/user, rotation-residual, and total
  delay/rate/accel/jerk/snap terms in SI and sample-based units;
- the continuous exact model versus the value actually applied by integer and
  fractional delay tracking;
- station azimuth/elevation, `csc(elevation)` with an explicit validity flag, and baseline `u/v/w`; and
- every source-vector/delay-mode alternative relative to the active model,
  including phase differences with the constant, linear, and quadratic terms
  successively removed.

The same run writes a per-second
`model_diagnostics_<ANT1>_<ANT2>_<EPOCH>.tsv` under the correlation output
directory. It contains the active composite model and 16 model variants: all
three source-vector paths crossed with all five geometric-delay paths, plus the
active model with DUT1/xp/yp forced to zero. `pnm-era-engineering` is included
only as a transform/sign control; it is not the standard CIO-plus-ERA model.
`--model-diagnostics` also enables the existing
`delay_model_<ANT1>_<ANT2>_<EPOCH>.tsv` dump. Collect both TSV files and the
`.info` file when comparing against `frinZ`; no additional correlation is
needed for this model-only comparison.

To keep the high derivatives stable against MJD `f64` rounding, diagnostic
rate/acceleration/jerk/snap use seven-point central stencils with respective
steps of 30/60/120/300 seconds. This changes only the reported diagnostic
derivative estimates. The production per-frame delay correction and the
resulting `.cor` numerics are unchanged.

The reported phase is the phase correction applied by `yi-corr`, not the
residual phase subsequently measured by `frinZ`. For baseline delay
`tau = arrival_time_ant2 - arrival_time_ant1`, the convention is:

```text
correction phase [cycles] = -frequency_hz * tau_s
fringe rate        [Hz]    = -frequency_hz * d(tau)/dt
phase acceleration [Hz/s]  = -frequency_hz * d2(tau)/dt2
phase jerk         [Hz/s2] = -frequency_hz * d3(tau)/dt3
```

For the printed degree polynomial
`phase(dt) = c0 + c1*dt + c2*dt^2 + c3*dt^3 + c4*dt^4`, the coefficients are
`c1=-360*f*tau1`, `c2=-180*f*tau2`, `c3=-60*f*tau3`, and
`c4=-15*f*tau4`. Thus the cubic coefficient contains the required `1/6`
factor and must not be compared directly with the third derivative. The
`delta_phase_after_linear` column exposes quadratic and higher differences;
`delta_phase_after_quadratic` isolates cubic and higher differences.

`--model-sweep` is the unattended full-correlation counterpart:

```bash
target/release/yi-corr \
  --sc observation.xml \
  --raw raw \
  --cor cor \
  --model-sweep
```

For a long run that must survive logout, redirect the parent console as well:

```bash
nohup target/release/yi-corr \
  --sc observation.xml \
  --raw raw \
  --cor cor \
  --model-sweep \
  > model_sweep.nohup.log 2>&1 &
```

Add `--usb` only when both antenna files are on USB-attached storage and
concurrent reads improve that enclosure. It does not change the signal-sideband
or correlation model.

It sequentially runs these five cases, each with `--model-diagnostics` and its
own stdout/stderr log:

| Directory | Source/delay/EOP case |
|---|---|
| `01_active` | Caller/XML/environment model unchanged |
| `02_mean_anchored_eop_zero` | `mean-gast` + `anchored`, DUT1=xp=yp=0 |
| `03_pnm_anchored_eop_zero` | `pnm-gast` + `anchored`, DUT1=xp=yp=0 |
| `04_pnm_vlbi_minus_eop_zero` | `pnm-gast` + first-order IERS-sign `vlbi-minus`, DUT1=xp=yp=0 |
| `05_pnm_vlbi_minus_active_eop` | `pnm-gast` + first-order IERS-sign `vlbi-minus`, caller/XML EOP |

Outputs are placed below `<cor-directory>/model_sweep/`; progress and exit
status are recorded in `model_sweep_status.tsv`. A failed case is recorded and
the remaining cases continue, but the parent command returns an error after the
sweep if any case failed. Unlike `--model-diagnostics`, this mode intentionally
repeats raw reading, FFT, and correlation five times. Five two-hour cases can
therefore require approximately ten hours.

Each case captures both stdout and stderr in
`model_sweep_stdout_stderr.log`. A validated `.model_sweep_ok` marker lets an
interrupted command resume without recomputing completed cases. The signature
covers the working directory, executable, forwarded arguments, `YI_*`
environment/file settings, schedule XML, EOP data, and selected/raw input file
state; it is checked before and after every case. Each `.cor` header, exact size,
sector count, and artifact fingerprint must still match its marker. A Unix
`flock` inherited by the active child prevents overlapping sweeps even if the
parent is terminated.

The correlation uses nominal troposphere when source and ground-station
coordinates are available and no measured or explicit setting is supplied.
Configure measured troposphere and first-order ionosphere using the
[atmosphere inputs](docs/atmosphere.md). Geometric variant
comparisons exclude atmosphere, while applied group delays include enabled
corrections. `yi-corr` currently does **not** model solid-Earth tide, ocean loading, pole tide, station velocity, antenna axis
offset, or gravitational delay. A changing differential tropospheric slant
path at low elevation can produce a smooth nonlinear residual delay and an
apparently quadratic or cubic fringe phase. The printed elevation and
`csc(elevation)` values are provided to test that possibility; a model sweep
must not be interpreted as proving that a remaining jerk is a clock polynomial
or a correlator time-origin error.

#### `.cor` clock fields are metadata

The `.cor` file header carries station clock delay/rate from XML `<clock>` for
GICO3-compatible header display. The written complex XCF spectrum is already the
result of yi-corr correlation processing; `fringe`/`frinZ` residual delay/rate
searches operate on that complex spectrum and should not be interpreted as
applying clock metadata from the `.cor` header.

#### Process baseline order and closure

For schedule XML, station keys define the participating antennas. The optional
`<process><baseline>...</baseline></process>` list defines the baseline order.
For multiple stations, requested baselines must form closure over the process
station set. This keeps multi-baseline correlation products internally
consistent.

#### Large read-align delay uses zero padding, not shorter integration

When clock/geometric delay shifts one antenna by a large amount, the correlator
keeps the requested process length. Missing data outside the available raw
window are zero-filled. Therefore a 5-second process remains a 5-second `.cor`
sector even if only 4 seconds contain overlapping raw samples after read
alignment. This matches the GICO3 behavior where nonexistent signal components
are represented by zeros rather than shortening the integration time.

### Frequency Shift, Hermitian Completion, and XCF Phase Correction

GICO3-compatible frequency handling follows this conceptual order:

1. decode packed samples
2. normalize sideband (`LSB -> USB` when requested)
3. apply fringe/rotation terms
4. FFT
5. shift spectra onto the XML frequency grid
6. apply fringe-rotation phase-slope correction
7. integrate ACF/XCF products

The XML `<frequency>` value is the correlation reference frequency. Per-antenna
`<rotation>` shifts the sampled band onto this XML grid. For example, if
YAMAGU32 covers `8192..8704 MHz` and USUDA64 covers `8080..8592 MHz`, then
`USUDA64 rotation=-112 MHz` shifts the USUDA64 spectrum onto the same
`8192..8704 MHz` XML grid.

Because the input samples are real-valued before FFT, the FFT spectrum has
Hermitian symmetry:

```text
X[N-k] = conj(X[k])
```

`yi-corr` stores and outputs the positive-frequency side. When a frequency
shift asks for a bin outside the stored positive-frequency range, the missing
bin is reconstructed using this Hermitian relation.

For an output/XML grid bin `k_grid` and integer shift `r_bins`:

```text
k_raw = k_grid - r_bins
```

If `k_raw` is outside the positive-frequency half:

```text
X_raw[k_raw] = conj(X_raw[N - k_raw])
```

This is sufficient for ACF power spectra because:

```text
|X[k]|^2 = |conj(X[k])|^2
```

For XCF, however, phase matters:

```text
C12[k] = X1[k] * conj(X2[k])
```

Therefore the fractional-delay phase correction must use the same frequency
axis as GICO3. Since GICO3 applies phase-slope correction after frequency
shift, the bin index used for this correction is the shifted XML/grid bin, not
the raw signed FFT bin.

The XCF fractional-delay correction is:

```text
phase_corr[k] = exp{-j 2*pi*df*(k1_grid*eps1 - k2_grid*eps2)}
```

where:

- `df = sampling_rate / fft`
- `eps1`, `eps2` are the fractional residual delays for antenna 1 and 2
- `k1_grid`, `k2_grid` are bin indices after frequency shift onto the XML grid

This detail is important for the non-overlap/image part of a shifted real FFT.
Using raw signed bins after Hermitian completion gives correct-looking ACF
power but breaks XCF phase coherence in the image region. `fx-corr 2.0.4`
uses shifted XML/grid bins for XCF phase-slope correction.

### Cor Normalization (Quantization-Loss Corrected)

`yi-corr` writes `.cor` with a fixed, physically motivated normalization (GICO3-compatible), including quantization-loss correction.

- Core formula:
  - `inv = 1 / (0.5 * P * nf * fft^2)`
  - `nf`: number of integrated FFT frames in the sector
  - `fft`: FFT length
  - `P`: quantization power term from level map
- Quantization power terms:
  - `P11 = mean(level1^2)` for `A1xA1`
  - `P22 = mean(level2^2)` for `A2xA2`
  - `P12 = sqrt(P11 * P22)` for `A1xA2`
- Example (typical 2-bit levels `[-1.5, 0.5, -0.5, 1.5]`):
  - `mean(level^2) = 1.25` (quantization-loss correction term)

About the `0.5` factor:

- This `0.5` is for **one-sided FFT storage** (`0..Nyquist` bins only in `.cor`).
- It is **not** the same concept as receiver **LSB/USB sideband** setting.

Performance:

- `--cpu <N>`
- `--no-affinity` (keep worker count; disable pinning and CPU reservations)
- `--chunk-frames <N>`
- `--usb` (read the two antenna files concurrently on USB-attached storage; unrelated to USB signal sideband)
- `--pipeline-depth <N>`

Diagnostics:

- `--stdout` (yi-corr only; also save concise stdout to `./stdout/stdout_<START_TAG>_<NANOSECONDS>_<PID>.log`; ZIP `.info` details are automatic under `--cor`)
- `--debug` (writes full-frame debug log to `<schedule_dir>/debug_yi-corr/debug_<epoch>.log`)
- `--model-diagnostics` (one correlation plus per-second 16-variant model comparison)
- `--model-sweep` (five sequential full-correlation model cases)
- `--mkxml`

Advanced hidden:

- `--process-index <N>`
- `--delay-reference ant1|ant2`
- `--compact-logs`

<!-- yi-corr-v302-grid-origin-notes:start -->
### `3.0.2` validation update: HITACH32 frequency-grid origin is a Hz-level backend convention

> This is the historical `3.0.2` interpretation. Expressing the empirical value in
> Hz does not establish its physical origin. Its origin must be independently
> verified before treating it as confirmed station/backend metadata or
> transferring it to another implementation.

Version `3.0.2` clarifies and generalizes the HITACH32 frequency-grid correction.  The correction must not be interpreted as a fixed `-1 bin` shift.  It is a small station/backend frequency-origin offset expressed in physical frequency units:

```text
HITACH32 frequency_grid_origin_offset_hz = -976.5625 Hz
```

The number of FFT bins corresponding to this offset depends on the FFT resolution:

```text
offset_bins = round(offset_hz / df_hz)
df_hz       = fs_hz / fft_len
```

For the YI data discussed here, `fs = 1024 MHz`.

At high spectral resolution:

```text
FFT = 1048576
df  = 1024e6 / 1048576 = 976.5625 Hz/bin

HITACH32 offset = -976.5625 Hz = -1 bin
```

At low spectral resolution:

```text
FFT = 8192
df  = 1024e6 / 8192 = 125000 Hz/bin

HITACH32 offset = -976.5625 Hz = -0.0078125 bin
round(...)      = 0 bin
```

Therefore the correct rule is not:

```text
HITACH32 offset = always -1 bin
```

but instead:

```text
HITACH32 offset = -976.5625 Hz
```

This distinction is essential.  A fixed `-1 bin` correction is appropriate for `FFT=1048576`, where one bin is 976.5625 Hz, but it would become a 125 kHz shift at `FFT=8192`.  Such a large artificial shift can decorrelate low-resolution continuum data.  The correction must therefore be stored as a station/backend frequency offset and converted to bins only after the FFT length is known.

#### How the correction was identified

The correction was first identified using the G9.62 maser scan.  The maser line is narrow, so the auto-correlation spectra provide a direct check of the frequency-bin placement.  In this scan, YAMAGU32 and HITACH32 used the same RF setup, the same bandwidth, the same nominal sideband, zero rotation, and the same output frequency grid.  Therefore the maser line should appear at the same `.cor` frequency bin after decoding and FFT-to-XML-grid mapping.

Before the correction, the HITACH32 ACF line appeared approximately one high-resolution bin lower than the YAMAGU32 line.  The offset followed HITACH32 when the baseline order was reversed, so it was not an `ant2`-specific read-align, delay, or phase-slope effect.  The same G9.62 data also included a same-format YAMAGU32--YAMAGU34 control baseline; that pair did not require this offset.  This separated the problem from a general LSB convention, `.cor` writer convention, or FFT endpoint convention, and pointed to a HITACH32 station/backend frequency-grid origin convention.

With the `3.0.2` Hz-based correction, G9.62 at `FFT=1048576` gives:

```text
YAMAGU32:
  station_offset = 0
  env_offset     = 0
  total_offset   = 0
  ACF peak       = 69865/69866

HITACH32:
  station_offset = -1
  env_offset     = 0
  total_offset   = -1
  ACF peak       = 69864/69865/69866
```

The remaining sector-to-sector one-bin scatter is expected for a narrow line sampled near a channel maximum with finite integration.  The important point is that HITACH32 is no longer systematically displaced by one bin relative to YAMAGU32.

The corrected G9.62 cross-power is recovered with frequency search:

```bash
frinZ --in <corfile> --freq --search deep --len 5
```

Typical result:

```text
Amp       ≈ 1431 %
SNR       ≈ 917
Frequency ≈ +68.2275391 MHz
```

This confirms that the corrected grid placement recovers the narrow-band maser signal.

#### Continuum validation at `FFT=8192`

Ordinary continuum fringe searches often use a shorter FFT.  For `FFT=8192`, the HITACH32 offset of `-976.5625 Hz` rounds to zero bins.  Thus low-resolution continuum processing is not forced to apply a spurious 125 kHz shift.

For NRAO530 at `FFT=8192`, yi-corr recovers a normal continuum fringe comparable to GICO3:

```text
NRAO530, FFT=8192, yi-corr:
  Amp ≈ 0.755 %
  SNR ≈ 733

NRAO530, FFT=8192, GICO3:
  Amp ≈ 0.724 %
  SNR ≈ 709
```

This explains why earlier low-resolution continuum tests did not appear to need a `-1 bin` correction: at this FFT length, the physically correct HITACH32 offset is smaller than one coarse channel and rounds to zero bins.

#### Continuum validation at `FFT=1048576`

VLBI delay searches may also use `FFT=1048576`.  In that case, the same `-976.5625 Hz` correction becomes exactly one bin.  This was tested with the continuum source NRAO530.

With the default HITACH32 correction enabled:

```text
NRAO530, FFT=1048576, HITACH32 correction enabled:
  Amp ≈ 0.759 %
  SNR ≈ 980.5
```

When the correction was deliberately canceled with:

```bash
YI_ANT2_GRID_OFFSET=1
```

the same scan dropped to:

```text
NRAO530, FFT=1048576, HITACH32 correction canceled:
  Amp ≈ 0.015 %
  SNR ≈ 19.3
```

This is the decisive validation.  The HITACH32 correction is not a maser-specific adjustment.  It is also required for high-resolution continuum processing.  Therefore it should be treated as station/backend metadata, not as a hand-tuned operation for a particular source.

#### Operational interpretation

The correct behavior is:

```text
HITACH32 correction_hz = -976.5625 Hz
offset_bins = round(correction_hz / (fs_hz / fft_len))
```

Consequently:

```text
FFT=1048576:
  df = 976.5625 Hz/bin
  offset_bins = -1

FFT=8192:
  df = 125000 Hz/bin
  offset_bins = 0
```

This resolves the apparent contradiction between the old continuum tests and the high-resolution maser/VLBI tests.  Low-resolution continuum processing did not need an apparent `-1 bin` correction because the physical offset rounded to zero bins.  High-resolution spectral-line and delay-search processing does need the correction because the same physical offset becomes one FFT bin.

#### Maser and continuum should be validated with different fringe-search modes

A narrow-band maser should be evaluated with frequency search enabled:

```bash
frinZ --in <corfile> --freq --search deep --len 5
```

If a narrow-band maser `.cor` file is evaluated only with a broad-band delay/rate search, the signal may appear weak or may be assigned an unphysical residual delay.  This is an analysis-mode issue, not a correlator failure.

For continuum sources such as NRAO530, the standard delay/rate search remains appropriate:

```bash
frinZ --in <corfile> --search deep
```

This distinction is important when validating the same correlator using both continuum calibrators and narrow-band maser targets.

#### Diagnostic overrides

The environment variables such as:

```text
YI_ANT2_GRID_OFFSET
```

are diagnostic overrides.  They are useful for controlled tests, for example canceling the built-in HITACH32 correction to prove that the correction is required.  They should not be treated as normal production parameters.

The production correction should be derived from station/backend metadata:

```text
station_grid_origin_offset_hz("HITACH32") = -976.5625 Hz
```

and converted to FFT bins internally.

#### Implication for future GPU or streaming implementations

Any future GPU implementation must preserve this correction in physical frequency units.  The correction must not be hard-coded as a fixed bin shift unless the FFT length is fixed.  The recommended metadata path is:

```text
station/backend name
  -> frequency_grid_origin_offset_hz
  -> df_hz = fs_hz / fft_len
  -> offset_bins = round(offset_hz / df_hz)
  -> FFT-to-output-grid mapping
```

This keeps the behavior consistent across low-resolution continuum processing, high-resolution continuum delay searches, and narrow-band maser processing.
<!-- yi-corr-v302-grid-origin-notes:end -->

## Compatibility Change Log

This section summarizes the GICO3-compatibility fixes made during the 1.1.x
series. Versions not listed here were intermediate builds or unrelated local
state.

| Version | Summary |
|---|---|
| `4.2.2` | Automatically overlaps RAW reads with delay preparation and bit statistics when input waits make the extra compute parallelism worthwhile, and returns that worker to FFT processing when input is fast. Reports the measured overlap time. |
| `4.2.1` | Keeps yi-corr run logs readable during processing and after interruption, adds per-scan compute/input-wait timings to the console, and reports scans without complete FFT frames. |
| `4.2.0` | Adds dynamic worker distribution for correlation and phased-array synthesis, and extends `--cpu-auto` to phased-array runs. Reduces FFT working memory and input chunk size, speeds up retained-band FFTs, packed histograms, voltage summation and quantization, and reports reader/compute queue waits. |
| `4.1.0` | Adds delay- and fringe-corrected phased-array voltage synthesis with metadata for downstream VLBI correlation. Preserves exact requested observation intervals for unequal-rate inputs by processing partial final FFT frames and normalizing by valid samples. |
| `4.0.0` | Adds pre-FFT complex fringe rotation for accurate spectral-line correlations and short-window/integration controls for pulsar and FRB processing. Removes station-name-specific frequency-bin shifts and unused XCF implementation. Improves correlation hot-path memory reuse, read/decode reporting and sub-second timestamps. |
| `3.12.0` | Correlates unequal station sampling rates using equal-duration native FFTs and the common RF band. Adds native delay tracking, FFT-origin phase alignment, per-station power normalization, narrow-band output metadata and synthetic containment tests. |
| `3.10.5` | Writes `.info` as ordinary ZIP32/Deflate containing one UTF-8 `info.txt`, compatible with zipcat and zedit without renaming. Retains gzip reading in analysis/benchmark tools and provides a converter that preserves archived originals. |
| `3.11.0` | Adds station XML/UTC CSV atmosphere providers: STEC/VTEC first-order ionosphere with separate group alignment and dispersive spectral phase, measured zenith paths or Saastamoinen weather delays with Niell mapping. Preserves default/legacy nominal processing and records models in ZIP `.info`. |
| `3.10.4` | Saves full yi-corr diagnostics for every scan automatically as gzip-compressed `.info` in the correlation directory. Shows concise source/baseline/parameter summaries, throttled progress and completion on stdout; `--stdout` additionally saves that concise console output. |
| `3.10.3` | Fixes concurrent CPU allocation: reserves only the logical CPUs actually used, allows free SMT siblings, and removes the mandatory two-CPU reserve. Supports 15+15 and 15+17 jobs on 32 logical CPUs without changing the first job's affinity. Reconciles unused SMT claims from running older versions on Linux. |
| `3.10.2` | Names joint C/X cross- and auto-correlation products `ANT1_ANT2_YYYYDDDHHMMSS_mbcx.cor` (repeating the station name for ACF), preserving both physical RF grids and the joint format. frinZ 5.4.0 detects the format by its header. |
| `3.10.1` | Fixes integration-rate log units (20 Hz was displayed as 0.05 Hz), identifies the multiband solution override separately from XML output, and displays observation seconds alongside sector counts. Correlation timing and data products are unchanged. |
| `3.10.0` | Adds one CX XML with separate C/X RAW directories, native and joint multiband ACF outputs, and automatic QA PNG/TSV/parameter products. Final output follows the XML rate; 20 Hz is only the default calibrator solution pass. Restricts the main/auxiliary thread masks and reserves physical cores including SMT siblings across concurrent yi-corr/yi-phasedarray processes. |
| `3.9.0` | Adds simultaneous two-band correlation with actual RF coordinates, shared residual delay/rate, and unknown IF-phase calibration. Strong-calibrator solutions can be applied across target scans before integration, without fitting faint-target noise. Outputs frequency-aware `.mbcor`, correction tables, and native band `.cor`; includes a streaming weighted complex-visibility exporter. See [multiband processing](docs/fx-corr-multiband.md). |
| `3.8.0` | Reuses per-worker decode/FFT/accumulation buffers across input chunks, fuses phased spectrum mapping/correction/synthesis, skips unused diagnostics, and quantizes directly into packed output with precomputed bit-shuffle tables. Adds `--no-affinity` at unchanged worker counts and an ACF-free fast kernel for internal XCF-only workflows. Includes reproducible [throughput measurements](docs/fx-corr-performance.md) and mixed-bit/rotated-grid output regression tests. |
| `3.7.0` | Adds coordinated CPU-core allocation for concurrent yi-corr processes and reuses partial correlation accumulators to improve compute throughput. |
| `3.6.0` | Release after validating the nominal troposphere correction on the 890 km YAMAGU32--HITACH32 VLBI baseline; residual short-timescale phase fluctuations remain as atmospheric variability. |
| `3.5.6` | Adds the nominal troposphere delay model to the `--vlbi` preset. The delay is applied consistently to sample alignment, the geometric delay table, and fringe phase, with independent geometry and atmosphere validation. |
| `3.5.5` | Runs both frinZ rate and acceleration phase solutions, uses the emitted corrected Rate/Acel values, re-correlates both candidates, and selects the statistically supported model by residual-phase BIC. The audit records residual phase standard deviation/RMS, rate RMS, delay MAD, and median S/N; candidate scans are resumable. |
| `3.5.4` | Corrected automatic `frinZ --search acel` interpretation from radians to degrees. For the fitted degree polynomial `c2*t^2+c1*t+c0`, L clock increments are now `delay=c0/(360*f)`, `rate=c1/(360*f)`, and `accel=c2/(180*f)`. The resume final-solution signature is unit-tagged so v3.5.3 phasecal-on and phased products are invalidated while valid phasecal-off and group-delay products remain reusable. |
| `3.5.3` | Added atomic scan-level automatic gain-calibration resume state in `gain_correlation/gain_phasecal.resume`. Complete phasecal-off, group-delay, phasecal-on, and phased-raw scans are validated and reused; complete pre-resume phasecal-off products can be adopted. Changed XML or command conditions are rejected by a workflow fingerprint, and changed delay/phase solutions invalidate only dependent stages. |
| `3.5.2` | Fixed parsing of real frinZ peak tables whose epoch is split into `YYYY/DDD` and `HH:MM:SS` columns. The parser now selects the explicit residual-delay column for both split and compact epoch formats, preventing valid delay windows from being reported as zero. |
| `3.5.1` | Fixed automatic gain phase calibration to solve group delay explicitly before acceleration. All `--length`/`--loop --search peak` residual delays are collected; their outlier-resistant median is applied to L in an intermediate XML and verified by a new gain correlation pass. `--search acel --frequency` then runs on the group-delay-corrected products, and the final XML combines median group delay with residual phase-delay, rate, and acceleration. The solution audit records every peak delay plus median, MAD, min, and max. |
| `3.5.0` | Added a fully unattended yi-phasedarray gain phase-reference workflow. `--gain-phasecal --gain-source NAME` correlates and timestamp-preserving merges all K-L gain scans, runs `frinZ --search acel --frequency`, absorbs the quadratic phase into the L delay/rate/acceleration polynomial at an absolute epoch, writes a corrected schedule without overwriting the input, produces phasecal-off/on XCF verification files and a solution audit file, then synthesizes every target and gain scan. |
| `3.4.0` | Added gain phase-calibration comparison to yi-phasedarray. A calibrated XML plus `--gain-uncalibrated-sc` now writes XCF-only Y32--Y34 `gain_phasecal_off` and `gain_phasecal_on` products before phased synthesis, requires K-L baseline order, verifies that K is unchanged and that the XMLs differ only in the L clock calibration, and records the comparison provenance in phased raw metadata. |
| `3.3.0` | Added unattended three-station phased validation. yi-phasedarray selects the shortest closure baseline as the phased pair, preserves its input ACFs/XCF and pre-quantization phased ACF, correlates both component stations and the requantized virtual station against the independent station, and writes all raw/normalized complex visibilities, amplitudes, phases, Pearson coefficients, closure phase, prediction coherence, and residuals to one NPZ. Explicit process lengths now retain identical boundary-padded time grids in yi-corr and yi-phasedarray. |
| `3.2.4` | Preserved the nominal phased raw scan duration across a nonzero delay seek, padding only the unavailable EOF boundary instead of dropping complete FFT frames. |
| `3.2.3` | Preserved the original physical 32-bit VSREC word boundary during non-word-aligned delay seeks. The reader now starts at a preceding native word and leaves the remaining samples to FX integer/fractional delay correction, preventing the four spectral images caused by shuffle-after-bit-repack. |
| `3.2.2` | Fixed `yi-phasedarray` to restore the native sideband and the complete packed-data format bundle of the selected output-grid antenna. In particular, LSB input is converted back from the internal USB processing domain before requantization. |
| `3.2.1` | Fixed `yi-phasedarray` raw output to inherit antenna 1 physical shuffle ordering, so VSREC readers receive the same packed bit layout as the input instead of canonical internal ordering. |
| `3.2.0` | Optimized normal `yi-corr` ACF/XCF processing with direct contiguous FFT-bin accumulation for eligible grid mappings, added `--usb` concurrent per-antenna input readers for USB-attached storage, and added non-mutating `--model-diagnostics` plus the five-case `--model-sweep`; signal sideband, delay, fringe, and time models are unchanged from `3.1.x`. |
| `3.1.17` | Added optional `YI_READER_CORE` pinning for yi-corr input reader threads so one CPU can be reserved for RAID/input transfer control experiments. |
| `3.1.16` | Fused the normal `yi-corr` overlap ACF/XCF accumulation loop so the common full-overlap path reads each FFT bin once during correlation accumulation. |
| `3.1.15` | Added sampled compute breakdown timing for normal `yi-corr` workers, reporting decode, real-FFT, and accumulation fractions without timing every frame. |
| `3.1.14` | Added a normal `yi-corr` synth timing summary for delay-table generation, input receive wait, compute/reduce, and output/write phases so the next bottleneck can be measured directly. |
| `3.1.13` | Removed the obsolete `yi-acf` and `yi-xcf` binaries; `yi-corr` is now the single ACF/XCF correlator entry point. |
| `3.1.12` | Reused normalized `.cor` output buffers for normal `yi-corr` sector writes, avoiding per-sector/per-inband allocation during ACF/XCF/phased product serialization. |
| `3.1.11` | Reused `PackedSampleReader` instances in the `yi-corr` sector reader and skipped seeks when sector reads are byte-contiguous, reducing raw I/O open/seek overhead. |
| `3.1.10` | Precomputed real-FFT XML-grid bin maps for normal `yi-corr` accumulation, removing per-bin modulo/Hermitian mapping from the ACF/XCF hot loop while keeping arbitrary FFT lengths. |
| `3.1.9` | Fixed the normal `yi-corr` accumulation kernel from XML/CLI state before the frame loop and cached FFT debug mode outside the hot path. |
| `3.1.8` | Fused normal `yi-corr` FFT-bin accumulation so ACF/XCF update directly from mapped FFT bins without materializing XML-grid spectra unless pulsar folding or FFT debug needs them. |
| `3.1.7` | Reduced hot-loop allocation in `yi-corr` by reusing XML-grid FFT scratch buffers per worker and shifting bit-offset input reads in-place. |
| `3.1.6` | Grouped `--fringe <seconds>` quick-look outputs under `<cor>/fringe_yicorr_ql/<schedule-basename>/<process-epoch>/` so repeated process windows from one schedule stay together. |
| `3.1.5` | Changed `--fringe` to `--fringe <seconds>` quick-look output for `yi-xcf`/`yi-corr`: each interval writes integrated XCF spectrum PNG/TSV plus a lightweight 1D frequency-IFFT lag-fringe PNG/TSV. |
| `3.1.4` | Added XML `<stream><pulsar>...</pulsar></stream>` pulse-phase folding for `.cor` spectral products. Pulsar handling lives in `pulsar.rs`; optional DM correction assigns each frequency bin to a corrected pulse phase bin before ACF/XCF accumulation, and output files use `.pbinNN.cor` suffixes. |
| `3.1.3` | Made `yi-phasedarray` apply residual delay/fringe phase on the same XML-grid bins used by `yi-corr`, so phased raw synthesis differs from correlation only at the final beamforming/output step. |
| `3.1.2` | Added `--resacel <Hz/s>` to apply residual fringe acceleration from fringe fitting to the delay model, useful for long `yi-phasedarray` integrations when residual phase curvature remains. |
| `3.1.1` | Updated `yi-phasedarray` beamforming to use the same post-FFT XML-grid alignment as `yi-corr` before phased summing, so phased raw and phased `.cor` products follow the validated delay/grid tracking path. |
| `3.1.0` | Added XML `<stream><inband>N</inband></stream>` output splitting for pulsar and sub-band correlation workflows. `N` must be a power of two; split `.cor` files use `.chNbwBW.cor` names and carry sub-band observing frequency / effective bandwidth metadata. |
| `3.0.2` | Reinterpreted the HITACH32 grid-origin correction as a physical frequency offset (`-976.5625 Hz`) rather than a fixed `-1` bin shift. This gives `-1` bin at `FFT=1048576` but `0` bins at `FFT=8192`, preserving low-resolution continuum processing while fixing high-resolution maser and VLBI delay-search modes. Validated with G9.62 maser and NRAO530 continuum; canceling the correction at `FFT=1048576` reduced the NRAO530 SNR from about 980 to about 19. |
| `3.0.1` | Added validated station/backend frequency-grid-origin correction for HITACH32 (`-1` bin), ACF peak debug logging of station/env/total grid offsets, and documented the G9.62 maser validation. The same investigation showed that the YAMAGU32--YAMAGU34 factor-of-two amplitude loss was caused by a missing YAMAGU34 clock delay, not by ACF/XCF normalization. |
| `3.0.0` | Major delay-path stabilization release. Fixed the 0.5-sample boundary problem by keeping process/window read alignment fixed, avoiding residual re-splitting into per-frame integer shifts in the sector read-aligned path, and carrying the time-varying residual with the XCF phase slope. This removes sector-boundary phase jumps and one-sample residual-delay branch hopping seen by `fringe`/`frinZ`. |
| `3.0.1` | Added validated station/backend frequency-grid-origin correction for HITACH32 (`-1` bin), ACF peak debug logging of station/env/total grid offsets, and detailed G9.62 maser validation notes. The same investigation showed that the YAMAGU32--YAMAGU34 factor-of-two amplitude loss was caused by a missing YAMAGU34 clock delay (`+1.72 us`), not by ACF/XCF normalization. |
| `1.1.1` | Core GICO3-compatible semantics were stabilized: station-key baseline order, multi-baseline closure, reverse default shuffle, XML clock epoch as delay reference, requested-length zero padding for large read-align delays, `.cor` output generation, and ACF/XCF file naming. |
| `1.1.8` | Added explicit logging for read-align residual delay and the residual-delay correction target antenna. |
| `1.1.9` | Trial change to delay phase reference. This reduced SNR on validation data and was not kept as the final direction. |
| `1.1.21` | Added GICO3-style frequency-grid handling: XML `<frequency>` is the output reference, `<rotation>` shifts each sampled band onto that XML grid, and post-FFT bin shifting with Hermitian completion was introduced. ACF became GICO3-like, but XCF image-region phase was still wrong. |
| `1.1.22` | Fixed rotation/fringe LO interpretation: carrier phase uses the raw sampled band frequency, while `.cor` observing frequency remains the XML grid frequency. XCF amplitude recovered. |
| `1.1.23` | Trial XCF fractional-delay correction using raw signed FFT bins. This later proved wrong for the Hermitian-completed image region. |
| `1.1.24` | All correlation is USB-normalized; LSB-to-USB sign alternation now uses absolute raw-sample parity instead of per-FFT-block local parity. |
| `1.1.25` | `.cor` file headers now carry station clock delay/rate from XML `<clock>` metadata for GICO3-compatible headers. This metadata does not change the written XCF spectrum. |
| `1.1.26` | Trial source-coordinate-frame change during validation. |
| `1.1.27` | Reverted the `1.1.26` source-frame trial while other delay-model checks were still in progress. |
| `1.1.28` | Trial residual-delay sign change. Validation showed lower SNR on YAMAGU32/USUDA64, so this was reverted. |
| `1.1.29` | Reverted the `1.1.28` residual-delay sign trial and restored the higher-SNR convention. |
| `1.1.30` | Fixed XCF fractional-delay phase correction to use shifted XML/grid bins after frequency shift, matching GICO3 order. |
| `2.0.0` | Baseline release after GICO3-compatible frequency/rotation/sideband/clock semantics, Hermitian completion, and XCF grid-bin phase correction were consolidated. Superseded by `2.0.1` because intermediate local rebuilds reused the same version string while performance fixes were still in progress. |
| `2.0.1` | Disabled the continuous-decode-offset experiment and restored scratch-buffer reuse, but still performed per-bin trigonometric XCF phase correction and could stall before the first sector completed. |
| `2.0.2` | Invalid performance recovery attempt; do not use for validation. |
| `2.0.3` | Reverted runtime source to the known `src20260602B/src` integration path after `.cor` sector output stalled in 2.0.0-2.0.2. |
| `2.0.4` | Split rotation semantics: `<rotation>` uses only real overlapping signal bins for XCF, while `<rotation2>` opts into Hermitian-completion/image-band correlation. |
| `2.0.5` | Residual read-align delay is corrected fully in the frequency domain; frame-local integer zero-fill shifts are no longer used for the small post-seek residual. |
| `2.0.6` | Versioned install now reads the package version from `Cargo.toml` at runtime, so `cargo fx-corr` creates the new `yi-corr-vX.Y.Z` even while replacing an older `cargo-fx-corr`. |
| `2.0.7` | Reverted the full frequency-domain residual-delay experiment after validation decorrelated YAMAGU32/USUDA64; keeps absolute-sample LSB parity handling. |
| `2.0.8` | XCF fractional-delay phase correction now uses each antenna raw/physical FFT bin (`xml_bin - rotation_bins`) while output indexing remains on the XML grid. |
| `2.0.9` | Trial fixed-J2000 delay-model change. Validation decorrelated YAMAGU32/USUDA64 and moved the residual delay to thousands of samples; do not use for validation. |
| `2.0.10` | Reverted the `2.0.9` fixed-J2000 delay-model trial and restored precessed-to-date geometric delay tracking while keeping J2000 coordinates in `.cor` headers. |
| `2.0.11` | Trial GMST/GAST coordinate-frame change. Validation worsened YAMAGU32/USUDA64 residual delay/rate, so this was rejected. |
| `2.0.12` | Reverted the `2.0.11` GMST/GAST trial and restored the previous geometric model. Focus returns to raw read/decode ordering and delay application inside the correlator. |
| `2.0.13` | XCF paths now decode the integer-delay-shifted FFT window directly from the packed raw chunk instead of applying per-frame zero-fill shifts after decode. This removes artificial frame-boundary discontinuities from residual read-align correction. |
| `2.0.14` | Trial explicit-shuffle parse change. Validation decorrelated YAMAGU32/USUDA64, so this was rejected. |
| `2.0.15` | Reverted the `2.0.14` shuffle trial and restored the previous external-to-internal shuffle conversion. |
| `2.0.16` | Added per-frame delay diagnostics under `--debug`: full relative delay, post-read-align residual, antenna tau values, integer shifts, and fractional-delay terms are now printed for sampled frames and written for every frame in the debug log. |
| `2.0.17` | XCF phase-bin diagnostics are now printed in normal logs whenever XCF products are written, so rotation raw-vs-XML bin-index mistakes can be checked without debug mode. |
| `2.0.18` | Trial XCF phase-start change to the XML grid origin. Validation did not improve YAMAGU32/USUDA64 residual delay/rate, so it was reverted in `2.0.19`. |
| `2.0.19` | Normal yi-corr logs now include sampled per-frame delay-correction values for the first and last XCF sectors, making residual, antenna tau, integer shift, and fractional terms visible without debug mode. |
| `2.0.20` | Per-frame geometric delay-rate residual is no longer converted into changing integer raw-window shifts. The integer raw shift is fixed at the initial post-read-align residual, while the time-varying residual is carried by the XCF frequency-domain phase slope. |
| `2.0.30` | Rejected delay/frequency-path experiment: direct RF-overlap bin selection, antenna-based geometric delay table, positive residual convention, and positive-baseband XCF phase. Validation collapsed YAMAGU32/USUDA64 XCF, so this path was not kept. |
| `2.0.31` | Rejected sector-reader trial applied on top of the bad `2.0.30` frequency/delay path; produced only ~896 overlap bins and decorrelated the XCF. |
| `2.0.32` | Restored the stable `2.0.19` rotation/delay/frequency path, then added sector-based bit-exact raw reads. Each 1-second sector now re-computes integer read-align from `full_rel` while the frame delay model uses the same sector `d_seek`, preventing geometric-rate integer shifts from accumulating across long scans. |
| `2.0.33` | Rejected GMST trial. It worsened YAMAGU32/USUDA64 residual delay and rate, so the apparent-sidereal geometric path was restored. |
| `2.0.34` | Rejected no-fringe-rate-stopping trial. Leaving geometric rate entirely in the XCF phase decorrelated 10-second integrations on YAMAGU32/USUDA64, so this mode is not suitable as the default correlator path. |
| `2.0.35` | Restored the high-SNR `2.0.32` sector read-align and per-frame geometric delay correction after the rejected `2.0.33`/`2.0.34` trials. The remaining sign investigation should target fractional phase/carrier phase, not the integer raw read-align direction. |
| `2.0.36` | Rejected trial: reversing only the fractional-delay XCF phase-slope sign kept residual delay/rate nearly unchanged and cut YAMAGU32/USUDA64 amplitude roughly in half. |
| `2.0.37` | Rejected trial: reversing only carrier/fringe `fr_lo` phase sign fully decorrelated YAMAGU32/USUDA64 XCF. |
| `2.0.38` | Trial: restore all phase signs from the high-SNR path and change sector read-align reference from the first frame of each 1-second sector to the sector midpoint. Validation showed essentially identical residual delay/rate, so the sector reference point is not the cause. |
| `2.0.39` | Confirmed time-reference trial: evaluating the delay model 1.0 second later moved residual delay by about 94.6 samples while preserving high SNR, proving the remaining offset is a delay-model time reference issue. |
| `2.0.40` | Confirmed tuned model-time offset: +0.713 s reduced YAMAGU32/USUDA64 residual delay to ~0.03 sample and residual rate to ~1 mHz while preserving high SNR. |
| `2.0.41` | Promoted the +0.713 s model-time offset to a named constant, extended the geometric-delay table by the offset duration to avoid endpoint clamping, and logs the applied model-time offset. |
| `2.0.42` | Rejected trial: removing sector integer `d_seek` from carrier/fringe phase preserved delay but made residual rate much worse, so the absolute carrier phase must use full model delay. |
| `2.0.43` | Restored the confirmed `2.0.41` full-model-delay carrier phase after rejecting `2.0.42`. |
| `2.0.44` | Fixed exact-duration bookkeeping: requested integer-second windows now round to the nearest FFT-frame count when appropriate, and debug end-time display no longer floors 1799.999999-style floating-point durations to the previous second. |
| `2.0.45` | Reduced progress-log spam by throttling Synth I/O reader reports to 10-second intervals and terminating the carriage-return progress line before the final I/O summary. |
| `2.0.46` | Disabled intermediate Synth I/O reader reports in normal logs; progress now stays on one carriage-return line and only the final I/O summary is printed. |
| `2.0.47` | Added first/last-sector XCF phase-reference diagnostics showing model time, XML reference frequency, raw/XML phase bins, and fringe-mix phase so phase-origin drift can be separated from delay/rate residuals. |
| `2.0.48` | Rejected trial: changing carrier/fringe phase reference from raw sampled-band low frequency to XML-grid low frequency severely reduced YAMAGU32/USUDA64 SNR and reintroduced a large residual rate in deep search. |
| `2.0.49` | Restored the confirmed raw sampled-band low-frequency carrier/fringe phase reference after rejecting `2.0.48`. |
| `2.0.50` | Reorganized schedule stdout for multi-baseline closure runs: common schedule/stream parameters, baseline delay/band summary, and compact antenna parameters are printed separately to reduce repeated wide tables. |
| `2.0.51` | Unified schedule stdout format for single- and multi-baseline runs; all runs now use Schedule/Stream, Baseline, and Antenna parameter sections with compact long fields. |
| `2.0.52` | Replaced ASCII bordered schedule/baseline/antenna parameter tables with plain sectioned key/value output, with antenna parameters grouped per antenna. |
| `2.0.53` | Added `--model-time-offset` so the empirical delay-model time reference can be swept at runtime, and logs its geometric-rate sample equivalent for diagnosing the 0.713 s offset. |
| `2.0.54` | Added EOP-aware geometric-delay controls (`--dut1`, `--tt-utc`, `--xp`, `--yp`) and uses separate UT1/TT epochs plus optional polar motion in the delay model for long-baseline GICO3 comparisons. |
| `2.0.55` | Moved EOP and delay-model time-offset control into schedule XML (`<eop>`, `<delay-model>`) for XML-driven correlation runs; CLI values are now only non-XML fallbacks. |
| `2.0.56` | Removed empirical delay-model time-offset defaults: schedule XML and non-XML fallback now default to time-offset=0.0 unless explicitly specified. |
| `2.0.57` | Rejected trial: full IAU 2006/2000A J2000-to-ITRS vector transform moved YAMAGU32/USUDA64 geometric delay by about -32 samples and worsened the residual delay. |
| `2.0.58` | Reverted the rejected `2.0.57` source-vector transform and restored the previous precessed-to-date apparent-sidereal delay path for continued timing investigation. |

Practical validation notes:

- ACF can look correct even when XCF image-region phase is wrong, because ACF uses power and is insensitive to complex conjugation phase.
- XCF must preserve phase after frequency shift; otherwise non-overlap/image-band bins lose coherence and SNR drops.
- `fringe`/`frinZ` residual delay/rate are measured from the complex spectrum itself. They should not be treated as corrections read from `.cor` clock metadata.
- For connected-element interferometer data, a non-zero residual rate can also come from applying VLBI geometric fringe tracking to data that should be correlated with zero geometric rate.

## Performance tuning notes

1. Use release build only.
2. Keep `--cpu` near physical/logical core availability.
3. Usually start with automatic `--chunk-frames` and `--pipeline-depth`; tune only if needed.
4. Storage matters:
   - NVMe > SATA SSD > HDD/RAID
   - first run may be slower due to cold page cache
   - for two input files on USB-attached storage, `--usb` reads the antenna streams concurrently while preserving sector boundaries, bit offsets, and EOF zero padding
5. Very large `.raw` (10s of GB to TB) is supported as streaming I/O; full-RAM loading is not required.
6. Process-window prefetch reads only the required scan window, not the whole file.

`--usb` changes only input scheduling. It does not select the receiver USB
(Upper SideBand) signal mode and does not change decoded samples or `.cor`
numerics. It does not split output integration sectors. An explicit
`--pipeline-depth` is respected as the I/O prefetch setting; USB mode reserves
one ready-queue slot for the sector pairer.

## Scan window and end-time handling

明示した XML/CLI process window は元の scan 時刻グリッドを保存する。coarse/read-align delay
によって片方の物理 read start が数 sample 後ろへ移っても出力をその分だけ短縮せず、境界の
不足 sample を zero-padding する。yi-phasedarray で length が未指定の場合も、delay 適用前の
2入力に共通する nominal file duration を仮想局の長さとして使う。yi-corr で明示 window が
ない場合だけは、read-align 後の保守的な共通 overlap 長を使う。

frame 数は常に完全な FFT frame に限定する。ただし理論上整数 frame となる秒数が浮動小数点
誤差で1 frame 短くならないよう、frame 数が整数から `1e-6` 以内なら nearest integer に丸め、
それ以外は floor する。出力 raw の最終 size check はこの frame 数を基準にする。

## CPU affinity (optional)

By default, compute workers and I/O are pinned even without a configuration
file. `--no-affinity` disables these pins and ignores the configuration below.
If present, this file selects the allowed CPU group:

- `$CARGO_HOME/tmp/yi-corr-affinity.txt`
- or `~/.cargo/tmp/yi-corr-affinity.txt`

Format: one affinity set per line.

Examples:

```text
0-15
16-31
```

When multiple lines exist, one slot is claimed via lock file so concurrent runs can use different core sets.

The input reader thread can also be pinned independently for I/O experiments:

```bash
YI_READER_CORE=0 yi-corr --sc schedule.xml --raw raw --cor cor --cpu 13
```

`YI_READER_CORE` accepts the same core-number syntax, but only the first available core is used. It must be inside the allowed CPU group. With `--cpu N` where N > 1, the selected I/O CPU is excluded from compute workers automatically. `--no-affinity` ignores this variable.

## Example full command (2-station corr)

```bash
time target/release/yi-corr \
  --sc test.xml \
  --raw raw \
  --cor test/ \
  --cpu 18
```

## Troubleshooting

- `Input files not found`
  - Check station names in XML and file naming pattern.
  - Or pass `--ant1/--ant2` explicitly.
- `No band overlap`
  - Check stream frequency/rotation/sideband consistency between stations.
- Large run-to-run wall-time variation
  - Commonly due to storage/cache state, not algorithmic change.
- Need ACF and XCF together
  - Use `yi-corr` as the ACF/XCF correlator entry point.

## External RAID (3 Gbps) operation tip

If raw data is on slow external RAID, total time can be dominated by I/O.
Use staged continuous processing:

1. stage next scan from external RAID to local fast cache
2. run `yi-corr` on local cache
3. overlap 1 and 2 (one-scan-ahead)

Helper:

```bash
python3 tools/continuous_corr_runner.py \
  --schedule /path/to/obs.xml \
  --raw-src-dir /mnt/external/raw \
  --cache-dir /tmp/yi-corr-cache \
  --cor-dir /path/to/cor \
  --yi-corr-bin target/release/yi-corr \
  --cpu 18 --chunk-frames 65536 --pipeline-depth 8
```

Notes:

- This keeps correlation throughput near `max(stage I/O, yi-corr compute)`.
- With two 2-bit streams at 1024 Msps, required input is about 4.096 Gbps; a 3 Gbps link cannot achieve true real-time without reducing data rate.
- When correlating both raw files directly from USB-attached RAID, add `--usb` to run one input reader per antenna. This can improve utilization when the enclosure and host support concurrent reads, but it cannot exceed the physical link bandwidth.

## Phase Check (No Fixed Offset)

When you want to test phase consistency without fitting a constant offset `C`,
use:

- `phi_pred = wrap180(360 * f_peak * delta_tau)`
- `residual = wrap180(phi_obs - phi_pred)`

Helper script:

```bash
python3 tools/phase_no_offset_check.py \
  --yi yi-corr-freq.txt \
  --ref gico3-freq.txt \
  --debug-dir /path/to/debug_yi-corr \
  --min-snr 20
```

Notes:

- By default, rows where yi/ref peak frequency differs are skipped.
- `delta_tau` is derived from each `debug_*.log` seek diagnostics.
- If debug logs are unavailable, you can use a fixed sample offset:

```bash
python3 tools/phase_no_offset_check.py \
  --yi yi-corr-freq.txt \
  --ref gico3-freq.txt \
  --delta-samples 5.3 \
  --allow-freq-mismatch
```

## License

MIT
