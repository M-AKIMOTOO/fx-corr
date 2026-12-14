use std::{
    f64::consts::TAU,
    fs,
    io::Read,
    path::{Path, PathBuf},
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

use num_complex::Complex;

fn temp_root() -> PathBuf {
    std::env::temp_dir().join(format!(
        "fx-corr-unequal-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ))
}

fn info(dir: &Path) -> String {
    let path = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .find(|p| p.extension().and_then(|s| s.to_str()) == Some("info"))
        .unwrap();
    let mut zip = zip::ZipArchive::new(fs::File::open(path).unwrap()).unwrap();
    let mut text = String::new();
    zip.by_name("info.txt")
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn spectrum(path: &Path, nfft: usize) -> Vec<num_complex::Complex<f64>> {
    let bytes = fs::read(path).unwrap();
    assert_eq!(bytes.len(), 256 + 128 + nfft / 2 * 8);
    bytes[384..]
        .chunks_exact(8)
        .map(|b| {
            num_complex::Complex::new(
                f32::from_le_bytes(b[..4].try_into().unwrap()) as f64,
                f32::from_le_bytes(b[4..].try_into().unwrap()) as f64,
            )
        })
        .collect()
}

#[test]
fn native_1024_and_32_msps_correlate_only_the_contained_16_mhz() {
    let root = temp_root();
    let raw = root.join("raw");
    fs::create_dir_all(&raw).unwrap();
    let nfft = 256usize;
    let narrow_fs = 32_000_000.0;
    let wide_fs = 1_024_000_000.0;
    let df = narrow_fs / nfft as f64;
    let epoch = "2000/001 00:00:00";
    // Lower edge, middle and upper edge containment; reverse station order;
    // mixed sidebands and both ordinary 8-bit and packed 2-bit data.
    for (case, wide_first, offset_mhz, sidebands, bits) in [
        (0, true, 0.0, ["USB", "USB"], 8),
        (1, true, 8.0, ["LSB", "USB"], 8),
        (2, false, 496.0, ["LSB", "LSB"], 8),
        (3, false, 8.0, ["USB", "LSB"], 2),
        (4, true, 8.0, ["USB", "LSB"], 8),
        (5, true, 8.0, ["LSB", "USB"], 8),
    ] {
        let rates = if wide_first {
            [wide_fs, narrow_fs]
        } else {
            [narrow_fs, wide_fs]
        };
        let rotations = if wide_first {
            [0.0, offset_mhz * 1e6]
        } else {
            [offset_mhz * 1e6, 0.0]
        };
        let tones: &[usize] = if bits == 2 { &[23] } else { &[5, 23, 71, 117] };
        let output_low = 6600e6 + offset_mhz * 1e6;
        // Track the wide station at its native rate in case 5. A drift of
        // 1.25 channels at the common band's center decorrelates without pre-FFT rotation.
        let delays = if case == 5 {
            [3.25e-9, 0.0]
        } else if wide_first {
            [0.0, 3.25e-9]
        } else {
            [0.0, -2.75e-9]
        };
        let rate = if case == 5 {
            1.25 * df / (output_low + narrow_fs / 4.0)
        } else {
            0.0
        };
        let levels = if bits == 8 {
            (0..256)
                .map(|i| (i as f64 - 127.5).to_string())
                .collect::<Vec<_>>()
                .join(",")
        } else {
            "-1.5,-0.5,0.5,1.5".into()
        };
        let shuffle = (0..32)
            .rev()
            .map(|i| i.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let station = |key: &str, name: &str, terminal: &str| {
            format!("<station key=\"{key}\"><name>{name}</name><pos-x>-3502544.587</pos-x><pos-y>3950966.235</pos-y><pos-z>3566381.192</pos-z><terminal>{terminal}</terminal></station>")
        };
        let xml = format!(
            r#"<schedule>
{}
{}
<clock key="A"><delay>{:.17e}</delay><rate>{rate:.17e}</rate></clock>
<clock key="B"><delay>{:.17e}</delay><rate>0</rate></clock>
<terminal name="t1"><speed>{}</speed><bit>{bits}</bit><level>{levels}</level></terminal>
<terminal name="t2"><speed>{}</speed><bit>{bits}</bit><level>{levels}</level></terminal>
<shuffle key="A">{shuffle}</shuffle><shuffle key="B">{shuffle}</shuffle>
<source name="SYNTH"><ra>00h00m00</ra><dec>+00d00m00</dec></source>
<stream><frequency>6600000000</frequency><fft>{nfft}</fft><output>7812.5</output>
<special key="A"><rotation>{}</rotation><sideband>{}</sideband></special>
<special key="B"><rotation>{}</rotation><sideband>{}</sideband></special>
</stream>
<process><epoch>{epoch}</epoch><length>{}</length><object>SYNTH</object><stations>AB</stations></process>
</schedule>"#,
            station("A", "ANT1", "t1"),
            station("B", "ANT2", "t2"),
            delays[0],
            delays[1],
            rates[0],
            rates[1],
            rotations[0],
            sidebands[0],
            rotations[1],
            sidebands[1],
            if case == 0 { 0.000128 } else { 0.000112 }
        );
        let xml = if case == 4 {
            xml.replace(
                "<name>ANT1</name>",
                "<name>ANT1</name><atmosphere stec-tecu=\"0\"/>",
            )
            .replace(
                "<name>ANT2</name>",
                "<name>ANT2</name><atmosphere stec-tecu=\"1\"/>",
            )
        } else {
            xml
        };
        for ant in 0..2 {
            let native_n = nfft * (rates[ant] / narrow_fs) as usize;
            let mut bytes = vec![0u8; native_n * 16 * bits / 8];
            for sample in 0..native_n * 16 {
                let t = sample as f64 / rates[ant];
                let mut v = 0.0;
                for (j, &bin) in tones.iter().enumerate() {
                    let rf = output_low + bin as f64 * df;
                    let baseband = rf - (6600e6 + rotations[ant]);
                    let station_delay = delays[ant] + if ant == 0 { rate * t } else { 0.0 };
                    let phase = TAU * baseband * t + j as f64 * 0.27 - TAU * rf * station_delay
                        + if ant == 1 && case == 4 {
                            TAU * (40.3e16 / 299_792_458.0) / rf
                        } else {
                            0.0
                        };
                    v += if bits == 8 { 12.0 } else { 1.3 } * phase.cos();
                }
                // A strong wide-band line outside the common RF must never
                // fold into the selected 16 MHz or change its amplitudes.
                if rates[ant] == wide_fs && bits == 8 {
                    v += 25.0 * (TAU * 250e6 * t + 0.83).cos();
                }
                if sidebands[ant] == "LSB" && sample % 2 != 0 {
                    v = -v;
                }
                if bits == 8 {
                    bytes[sample] = (v + 127.5).round().clamp(0.0, 255.0) as u8;
                } else {
                    let code = if v < -1.0 {
                        0
                    } else if v < 0.0 {
                        1
                    } else if v < 1.0 {
                        2
                    } else {
                        3
                    };
                    bytes[sample / 4] |= code << (2 * (sample % 4));
                }
            }
            fs::write(raw.join(format!("ANT{}_2000001000000.raw", ant + 1)), bytes).unwrap();
        }
        let mut reference = Vec::new();
        for mode in ["direct", "debug", "fold", "short-chunks"] {
            let schedule = root.join(format!("{case}-{mode}.xml"));
            fs::write(
                &schedule,
                if mode == "fold" {
                    xml.replace(
                        "<stream>",
                        "<stream><pulsar><period>1</period><bins>1</bins><dm>0</dm></pulsar>",
                    )
                } else {
                    xml.clone()
                },
            )
            .unwrap();
            let out = root.join(format!("{case}-{mode}"));
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_yi-corr"));
            for (key, _) in
                std::env::vars_os().filter(|(k, _)| k.to_string_lossy().starts_with("YI_"))
            {
                cmd.env_remove(key);
            }
            cmd.args([
                "--sc",
                schedule.to_str().unwrap(),
                "--raw",
                raw.to_str().unwrap(),
                "--cor",
                out.to_str().unwrap(),
                "--cpu",
                if mode == "short-chunks" { "4" } else { "1" },
                "--no-affinity",
            ])
            .env("YI_EOP_MODE", "none");
            if case != 0 {
                cmd.args(["--skip", "0.00001778125"]);
            }
            if mode == "debug" {
                cmd.arg("--debug");
            }
            if mode == "short-chunks" {
                cmd.args(["--chunk-frames", "3", "--read-batch-mib", "1", "--usb"]);
            }
            let result = cmd.output().unwrap();
            let stdout = String::from_utf8_lossy(&result.stdout);
            assert!(
                result.status.success(),
                "case={case} {mode}: {stdout}\n{}",
                String::from_utf8_lossy(&result.stderr)
            );
            assert!(stdout.contains("BW=16.000000MHz"), "{stdout}");
            assert!(
                stdout.contains("sampling=1024.000000MS/s FFT=8192"),
                "{stdout}"
            );
            assert!(
                stdout.contains("sampling=32.000000MS/s FFT=256"),
                "{stdout}"
            );
            assert!(stdout.contains("FFT-window=0.000008000s"), "{stdout}");
            let details = info(&out);
            assert!(!details.contains("skipped "), "{details}");
            if mode == "fold" {
                assert!(details.contains("Pulsar folding:"));
            }
            let path = fs::read_dir(&out)
                .unwrap()
                .map(|e| e.unwrap().path())
                .find(|p| {
                    p.file_name()
                        .unwrap()
                        .to_string_lossy()
                        .starts_with("ANT1_ANT2_")
                        && p.extension().and_then(|s| s.to_str()) == Some("cor")
                })
                .unwrap();
            let bytes = fs::read(&path).unwrap();
            // Header RF and sampling describe the actual narrow output grid.
            assert_eq!(
                f64::from_le_bytes(bytes[16..24].try_into().unwrap()),
                output_low
            );
            assert_eq!(
                i32::from_le_bytes(bytes[12..16].try_into().unwrap()),
                narrow_fs as i32
            );
            assert_eq!(
                i32::from_le_bytes(bytes[24..28].try_into().unwrap()),
                nfft as i32
            );
            let cross = spectrum(&path, nfft);
            for &bin in tones {
                assert!(
                    cross[bin].norm() > 1e-4,
                    "lost line at {bin}: {:?}",
                    cross[bin]
                );
                assert!(
                    cross[bin].arg().abs() < 0.03,
                    "case={case} {mode} bin={bin} phase={} amplitude={}",
                    cross[bin].arg(),
                    cross[bin].norm()
                );
                if bits == 8 {
                    let expected = 12.0_f64.powi(2) / (2.0 * (256.0_f64.powi(2) - 1.0) / 12.0);
                    assert!((cross[bin].norm()/expected - 1.0).abs() < 0.025, "incorrect native FFT normalization: case={case} bin={bin} got={} expected={expected}", cross[bin].norm());
                }
            }
            if mode == "direct" {
                reference = cross;
            } else {
                for &bin in tones {
                    assert!(
                        (cross[bin] - reference[bin]).norm() < 2e-7,
                        "chunk/grid dependent phase or power at {bin}"
                    );
                }
            }
        }
    }
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn unequal_rates_keep_five_exact_second_sectors_with_partial_ffts() {
    let root = temp_root();
    let out = root.join("cor");
    fs::create_dir_all(&root).unwrap();
    let schedule = root.join("scan.xml");
    fs::write(
        &schedule,
        r#"<schedule>
<terminal name="wide"><speed>4000</speed><bit>8</bit></terminal>
<terminal name="narrow"><speed>1000</speed><bit>8</bit></terminal>
<station key="A"><name>WIDE</name><pos-x>-3502544.587</pos-x><pos-y>3950966.235</pos-y><pos-z>3566381.192</pos-z><terminal>wide</terminal></station>
<station key="B"><name>NARROW</name><pos-x>-3502544.587</pos-x><pos-y>3950966.235</pos-y><pos-z>3566381.192</pos-z><terminal>narrow</terminal></station>
<source name="SYNTH"><ra>00h00m00</ra><dec>+00d00m00</dec></source>
<stream><label>yi-corr</label><frequency>100000000</frequency><fft>128</fft><output>1</output>
<special key="B"><rotation>23.4375</rotation></special>
</stream>
<process><epoch>2000/001 00:00:00</epoch><length>5</length><object>SYNTH</object><stations>AB</stations></process>
</schedule>"#,
    )
    .unwrap();
    let rates = [4000, 1000];
    let fft = [512, 128];
    let tone_bins = [26, 23];
    let df = 1000.0 / 128.0;
    let mut levels = String::new();
    for code in 0..256 {
        if code > 0 {
            levels.push(',');
        }
        levels.push_str(&(code as f64 - 127.5).to_string());
    }
    let shuffle = (0..32)
        .rev()
        .map(|i| i.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let raw = [0, 1].map(|ant| {
        // A different voltage in each second, with especially strong data
        // after the requested window to catch leakage from adjacent seconds.
        (0..6 * rates[ant])
            .map(|s| {
                let t = s as f64 / rates[ant] as f64;
                let amplitude = 13.0 + 18.0 * (s / rates[ant]) as f64;
                (127.5 + amplitude * (TAU * tone_bins[ant] as f64 * df * t + 0.17).cos()).round()
                    as u8
            })
            .collect::<Vec<_>>()
    });
    for (name, samples) in ["WIDE", "NARROW"].into_iter().zip(&raw) {
        fs::write(root.join(format!("{name}_2000001000000.raw")), samples).unwrap();
    }
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_yi-corr"));
    for (key, _) in std::env::vars_os().filter(|(k, _)| k.to_string_lossy().starts_with("YI_")) {
        cmd.env_remove(key);
    }
    let result = cmd
        .args(["--sc"])
        .arg(&schedule)
        .args(["--raw"])
        .arg(&root)
        .args(["--cor"])
        .arg(&out)
        .arg(format!("--level={levels}"))
        .args([
            "--shuffle",
            &shuffle,
            "--cpu",
            "1",
            "--no-affinity",
            "--chunk-frames",
            "3",
            "--read-batch-mib",
            "1",
            "--usb",
            "--troposphere",
            "off",
        ])
        .env("YI_EOP_MODE", "none")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    let bytes = fs::read(out.join("WIDE_NARROW_2000001000000_yi-corr.cor")).unwrap();
    let int = |off| u32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
    let float = |off| f32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
    let sector_bytes = 128 + 8 * (fft[1] / 2);
    assert_eq!(int(24), fft[1] as u32);
    assert_eq!(int(28), 5);
    assert_eq!(bytes.len(), 256 + 5 * sector_bytes);
    let epoch = int(256);
    for sec in 0..5 {
        let base = 256 + sec * sector_bytes;
        assert_eq!(
            [int(base), int(base + 4), int(base + 8), int(base + 12)],
            [epoch + sec as u32, 0, epoch + sec as u32 + 1, 0]
        );
        assert_eq!(float(base + 112), 1.0);
        let bin = base + 128 + 8 * tone_bins[1];
        let got = Complex::new(float(bin) as f64, float(bin + 4) as f64);
        let mut expected = Complex::default();
        // Evaluate the DFT on each sector independently, including only the
        // real samples of the final FFT. The wider station shares the same RF bin.
        for first_sample in (0..rates[1]).step_by(fft[1]) {
            let spectra = [0, 1].map(|ant| {
                let ratio = rates[ant] / rates[1];
                let first = sec * rates[ant] + first_sample * ratio;
                let end = (first + fft[ant]).min((sec + 1) * rates[ant]);
                raw[ant][first..end]
                    .iter()
                    .enumerate()
                    .map(|(i, &byte)| {
                        Complex::from_polar(
                            1.0,
                            -TAU * (tone_bins[ant] * i) as f64 / fft[ant] as f64,
                        ) * (byte as f64 - 127.5)
                    })
                    .sum::<Complex<f64>>()
            });
            let start_s = sec as f64 + first_sample as f64 / rates[1] as f64;
            expected +=
                spectra[0] * spectra[1].conj() * Complex::from_polar(1.0, -TAU * 23.4375 * start_s);
        }
        let level_power = (256.0_f64.powi(2) - 1.0) / 12.0;
        expected /= 0.5 * level_power * rates[0] as f64 * fft[1] as f64;
        assert!(
            (got - expected).norm() < 3e-6,
            "sector {sec}: {got} != {expected}"
        );
    }
    fs::remove_dir_all(root).unwrap();
}
