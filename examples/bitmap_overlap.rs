//! Measure fused AND-popcount against a separate AND buffer and population count.

use std::{hint::black_box, time::Instant};

use clap::Parser;
use kira_enrichment::{Error, Result, hardware};
use serde_json::json;

#[derive(Parser)]
struct Args {
    #[arg(long, default_value_t = 7, value_parser = clap::value_parser!(u32).range(1..=100))]
    repetitions: u32,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let backend = hardware::detect()?;
    let mut cases = Vec::new();
    for width in [16, 128, 1024, 8192] {
        for dense in [false, true] {
            // Offset by a word to exercise unaligned vector loads. Every
            // iteration reuses the same selection and the contiguous masks.
            let selection: Vec<u64> = (0..width + 1)
                .map(|i| if dense { u64::MAX } else { 1_u64 << (i % 64) })
                .collect();
            let masks: Vec<u64> = (0..width * 32 + 1)
                .map(|i| (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15))
                .collect();
            let (selection, masks) = (&selection[1..], &masks[1..]);
            let mut fused = [0; 32];
            let mut split = fused;
            let mut scratch = vec![0; width];
            let mut samples = Vec::new();
            let iterations = (8192 / width).max(16);
            for sample in 0..=args.repetitions {
                let mut timing = [0.0; 2];
                for index in 0..2 {
                    let method = (index + sample as usize) % 2;
                    let start = Instant::now();
                    for _ in 0..iterations {
                        if method == 0 {
                            hardware::bitmap_overlap_many(
                                backend,
                                black_box(selection),
                                black_box(masks),
                                &mut fused,
                            )?;
                            black_box(&fused);
                        } else {
                            for (count, mask) in
                                split.iter_mut().zip(black_box(masks).chunks_exact(width))
                            {
                                for ((dst, a), b) in
                                    scratch.iter_mut().zip(black_box(selection)).zip(mask)
                                {
                                    *dst = a & b;
                                }
                                *count = black_box(&scratch)
                                    .iter()
                                    .map(|word| word.count_ones() as usize)
                                    .sum();
                            }
                            black_box(&split);
                        }
                    }
                    timing[method] = start.elapsed().as_secs_f64() / iterations as f64;
                }
                if fused != split {
                    return Err(Error::Invalid(
                        "AND-popcount differs from a separate scan".into(),
                    ));
                }
                if sample != 0 {
                    samples.push(json!({"fused_batch_seconds": timing[0], "separate_scans_seconds": timing[1]}));
                }
            }
            cases.push(
                json!({"words_per_mask": width, "masks": 32, "dense_selection": dense,
                              "iterations_per_sample": iterations, "samples": samples}),
            );
        }
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "backend": format!("{backend:?}"), "architecture": std::env::consts::ARCH,
            "repetitions": args.repetitions, "cases": cases
        }))?
    );
    Ok(())
}
