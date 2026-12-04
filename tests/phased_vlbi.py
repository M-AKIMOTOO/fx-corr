"""End-to-end voltage and third-station oracles. Run with a yi-phasedarray binary."""

import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


TAG = "2000001000000"
EPOCH = "2000/001 00:00:00"
RF = 1_024_000_000
NAMES = ("YAMAGU32", "YAMAGU34", "HITACH32")


def schedule(path, fs, fft, bits, seconds, output_rate, stations):
    # Coincident positions isolate the injected clocks, LOs and receiver noise.
    codes = 2**bits
    levels = ",".join(str(i - (codes - 1) / 2) for i in range(codes))
    shuffle = ",".join(map(str, reversed(range(32))))
    xml = [
        f'<schedule><terminal name="q"><speed>{fs}</speed><channel>1</channel>'
        f"<bit>{bits}</bit><level>{levels}</level></terminal>"
    ]
    specials = []
    keys = "KLH"[: len(stations)]
    for key, name, (lo, sideband, delay, rate) in zip(keys, NAMES, stations):
        xml += [
            f'<station key="{key}"><name>{name}</name><pos-x>-3502544.587</pos-x>'
            "<pos-y>3950966.235</pos-y><pos-z>3566381.192</pos-z><terminal>q</terminal></station>",
            f'<clock key="{key}"><epoch>{EPOCH}</epoch><delay>{delay}</delay><rate>{rate}</rate></clock>',
            f'<shuffle key="{key}">{shuffle}</shuffle>',
        ]
        specials.append(
            f'<special key="{key}"><rotation>{lo}</rotation><sideband>{sideband}</sideband></special>'
        )
    pairs = " ".join("".join(pair) for pair in itertools.combinations(keys, 2))
    xml += [
        '<source name="SKY"><ra>00h00m00s</ra><dec>+00d00\'00</dec></source>',
        f"<stream><label>sky</label><frequency>{RF}</frequency><fft>{fft}</fft>"
        f"<output>{output_rate}</output>{''.join(specials)}</stream>",
        f"<process><epoch>{EPOCH}</epoch><length>{seconds}</length><object>SKY</object>"
        f"<stations>{keys}</stations><baseline>{pairs}</baseline></process></schedule>",
    ]
    path.write_text("\n".join(xml))


def run(binary, root, *options, output_name="out"):
    out = root / output_name
    cmd = [
        binary,
        "--sc",
        str(root / "scan.xml"),
        "--raw",
        str(root),
        "--output",
        str(out),
        "--troposphere",
        "off",
        "--cpu",
        "4",
        "--no-affinity",
        *options,
    ]
    env = {k: v for k, v in os.environ.items() if not k.startswith(("FX_", "YI_"))}
    result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    return out


def tone(binary, root):
    fs, fft, duration, frequency = 1_024_000, 1024, 0.064, 100_000
    skip = 13 / fs  # Neither a native packed-word boundary nor a whole LO cycle.
    t = np.arange(round(duration * fs) + 2 * fft) / fs
    for rot1, rot2, delay_samples, rate_hz in [
        (8000, 8000, 0, 0),
        (16000, 8000, 13.25, 500),
        (-8000, -16000, -13.25, -500),
        (16250, 8375, 13.25, 500),
        (-8625, 16750, -13.25, -500),
        (0, 12625, 13.25, 0),
    ]:
        # Put the clock error on the delayed receiver in either baseline order.
        # A clock tabulated at UTC t records a wavefront at t_rec=t+d+r*t.
        delayed = (abs(delay_samples) / fs, abs(rate_hz) / RF)
        stations = [
            (rot1, "USB", *(delayed if delay_samples < 0 else (0, 0))),
            (rot2, "LSB", *(delayed if delay_samples >= 0 else (0, 0))),
        ]
        schedule(root / "scan.xml", fs, fft, 8, duration, 125, stations)
        for name, (lo, sideband, delay, rate) in zip(NAMES, stations):
            tau = (delay + rate * t) / (1 + rate)
            phase = (frequency - lo) * t - (RF + frequency) * tau
            x = 32 * np.cos(2 * np.pi * phase + 0.3)
            if sideband == "LSB":
                x[1::2] *= -1
            np.rint(x + 127.5).astype("uint8").tofile(root / f"{name}_{TAG}.raw")
        out = run(binary, root, "--skip", str(skip), "--chunk-frames", "5")
        meta = dict(
            line.split("=", 1)
            for line in next(out.glob("*.raw.meta")).read_text().splitlines()
        )
        fmt = int(abs(rot2) < abs(rot1))
        ref = int(delay_samples < 0)
        assert (
            meta["reference_station"] == NAMES[ref]
            and meta["native_format_station"] == NAMES[fmt]
        )
        assert (
            float(meta["rotation_hz"]) == stations[fmt][0]
            and int(meta["first_sample"]) == 13
        )
        y = np.fromfile(next(out.glob("*.raw")), dtype="uint8").astype(float) - 127.5
        if stations[fmt][1] == "LSB":
            y[1::2] *= -1
        ts = (np.arange(len(y)) + 13) / fs
        _, _, delay, rate = stations[ref]
        phase = (
            2
            * np.pi
            * (
                (frequency - stations[fmt][0]) * ts
                - (RF + frequency) * (delay + rate * ts)
            )
            + 0.3
        )
        # Fit both quadratures on the native recording, including non-bin tones.
        # Check each group separately so a drift or phase reset cannot average away.
        fits = []
        for indices in np.array_split(np.arange(fft, len(y) - fft), 5):
            basis = np.column_stack((np.cos(phase[indices]), -np.sin(phase[indices])))
            re, im = np.linalg.lstsq(basis, y[indices], rcond=None)[0]
            fits.append(complex(re, im) / (32 * np.sqrt(2)))
        amp_error = np.max(np.abs(np.abs(fits) - 1))
        phase_error = np.max(np.abs(np.angle(fits, deg=True)))
        print(
            f"LO {rot1:+}/{rot2:+} Hz, rate {rate_hz:+} Hz: amplitude error {amp_error:.5f}, phase error {phase_error:.3f} deg",
            flush=True,
        )
        assert amp_error < 0.015 and phase_error < 0.6


def third_station(binary, root):
    fs, fft, seconds = 8192, 256, 121
    # The clock turns by 480 cycles over the 120 s retained after --skip.
    stations = [(0, "USB", 0, 0), (64.25, "LSB", -4 / fs, 4 / RF), (0, "USB", 0, 0)]
    schedule(root / "scan.xml", fs, fft, 2, seconds, 1, stations)
    rng = np.random.default_rng(75132)
    n = (seconds + 1) * fs
    t = np.arange(n) / fs
    field = np.fft.fft(rng.standard_normal(n))
    f = np.fft.fftfreq(n, 1 / fs)
    field[(f < 512) | (f > 3500)] = 0
    sky = np.fft.ifft(field)
    sky /= sky.real.std()
    for name, (lo, sideband, delay, rate) in zip(NAMES, stations):
        tau = (delay + rate * t) / (1 + rate)
        emission = (np.arange(n) - tau * fs) % n
        i = emission.astype(int)
        v = sky[i] + (emission - i) * (sky[(i + 1) % n] - sky[i])
        v *= np.exp(-2j * np.pi * (lo * t + RF * tau))
        samples = 0.30 * v.real + rng.standard_normal(n)
        if sideband == "LSB":
            samples[1::2] *= -1
        codes = np.digitize(samples, [-1.0, 0, 1.0]).astype("uint8").reshape(-1, 4)
        packed = np.bitwise_or.reduce(
            codes << np.array([0, 2, 4, 6], dtype="uint8"), axis=1
        )
        packed.tofile(root / f"{name}_{TAG}.raw")
    out = run(
        binary, root, "--phased-validation", "--process-index", "0", "--skip", "1"
    )
    with np.load(next(out.glob("*.npz"))) as z:
        bands = (z["frequency_if_mhz"] > 0.0007) & (z["frequency_if_mhz"] < 0.0033)
        vis = [z["visibility_" + key][:, bands] for key in ("y32_h", "y34_h", "y66_h")]
        assert vis[2].shape[0] == 120 and np.allclose(z["integration_s"], 1)
        assert np.allclose(np.diff(z["time_unix_s"]), 1)

        def snr(v):
            return abs(v.mean()) / v.imag.std(ddof=1)

        gains = [snr(vis[2]) / snr(v) for v in vis[:2]]
        per_second = vis[2].mean(axis=1)
        coherence = abs(per_second.mean()) / np.abs(per_second).mean()
        phase = np.angle(per_second.mean(), deg=True)
        freq_hz = z["frequency_if_mhz"][bands] * 1e6
        freq_phase = np.unwrap(np.angle(vis[2].mean(axis=0)))
        delay_samples = np.polyfit(freq_hz, freq_phase, 1)[0] * fs / (2 * np.pi)
        seconds = z["time_unix_s"] - z["time_unix_s"][0]
        rate_hz = np.polyfit(seconds, np.unwrap(np.angle(per_second)), 1)[0] / (
            2 * np.pi
        )
        print(
            f"120 s, 2-bit postquantization: S/N ratios {gains[0]:.3f}, {gains[1]:.3f}; temporal coherence {coherence:.5f}; mean phase {phase:.3f} deg; residual delay {delay_samples:+.4f} samples, rate {rate_hz:+.6f} Hz",
            flush=True,
        )
        assert min(gains) > 1.18 and coherence > 0.98 and abs(phase) < 3
        assert abs(delay_samples) < 0.1 and abs(rate_hz) < 0.0003

    # Reuse the published RAW in an ordinary VLBI schedule. Geometry and clock
    # follow the phase reference. The sidecar supplies recorder format and start.
    raw = next(out.glob("*.raw"))
    meta = dict(
        line.split("=", 1)
        for line in raw.with_suffix(".raw.meta").read_text().splitlines()
    )
    ref = meta["reference_station"]
    assert ref != meta["native_format_station"]
    xml = root / "scan.xml"
    xml.write_text(xml.read_text().replace(ref, "YAMAGU66"))
    normal = run(
        Path(binary).with_name("yi-corr"),
        root,
        "--process-index",
        str(1 + NAMES.index(ref)),
        "--ant1",
        str(raw),
        "--ant2",
        str(root / f"{NAMES[2]}_{TAG}.raw"),
        output_name="standalone",
    )
    name = next((out / "phased_validation").glob("YAMAGU66_HITACH32_*.cor")).name
    assert (normal / name).read_bytes() == (
        out / "phased_validation" / name
    ).read_bytes()


if __name__ == "__main__":
    binary = str(Path(sys.argv[1]).resolve())
    for experiment in (tone, third_station):
        with tempfile.TemporaryDirectory() as directory:
            experiment(binary, Path(directory))
