# srif-sift

SIFT features, their matching and a strictly causal tracker with place rigs: the rows `O`, `K`, `D` that the
estimator's place rigs use (`core/src/place.rs`), made from the two grey images of every second frame and a pose per
frame. A library with no dependency on the estimator; no dependency beyond `rayon` and `matrixmultiply`.

| file | what |
|---|---|
| `src/sift.rs` | the extractor: doubled image, Gaussian scale space (3 layers per octave), extrema of the differences refined to sub-pixel, contrast and edge tests, orientation histogram (every peak above 0.8 of the highest is a feature), 4 x 4 x 8 descriptor, root-SIFT; the strongest 900 extrema; the low contrast threshold for a dark image |
| `src/matcher.rs` | two images: nearest descriptor with ratio 0.78, mutual, distance under 0.7; then the matches consistent with one essential matrix (samples of 5, Sampson distance 0.004, refit on the inliers; `solver` 8: samples of 8 and the linear solution) |
| `src/five.rs` | the essential matrices through five matches (at most ten), the solver of the samples |
| `src/tracker.rs` | the tracker: backward matches over the lags 1, 2, 3, 5, 10, 20, 40, 80, 160 rigs, crossed and stereo pairs; identifiers never merged; place rigs every 3 m or 0.6 rad, at most 32, thinned with age; revisits against the standing place rigs only; no place rig on a vehicle |
| `src/aria.rs` | the camera model of the Aria grey cameras (tool and tests) |
| `src/main.rs` | the tool `srif-sift track` (feature `vrs`): the tracker alone on a recording with a stored trajectory |
| `src/prof.rs` | stage times of the extractor and the matcher (off unless `prof::enable()` is called; the estimator's `PROF=1` prints them) |
| `src/sift_ref.rs` | (tests only) the extractor as first written, one pixel at a time: what `sift.rs` is compared with bit for bit |

Inside the estimator: `LIVESIFT=1` (`core/src/livesift.rs`, switch table of `core/README.md`), on in the Aria profile
(`profiles/aria.env`, with `PLACE=2`), so a default run on LaMAria uses it; `LIVESIFT=0 PLACE=0` switches it off. It
needs no file and no tool besides the estimator.

    TARGET=vrs srif/build.sh test --release -p srif-sift                              # unit tests
    TARGET=vrs srif/build.sh build --release -p srif-sift --features srif-sift/vrs    # the tool
    srif-sift track <recording.vrs> <times.txt> <calibration.txt> <calibration.json> <trajectory> <out prefix>

Everything is deterministic: rows, sums and samples do not depend on the number of threads (the random samples of a
pair of images are seeded with the two image numbers).

Speed: the extractor and the descriptor rule of the matcher work on eight numbers at a time where the processor has
AVX (the blurs and the extrema) or AVX2 and FMA (the products of the descriptors, the nearest neighbours), and on one
at a time elsewhere; per number the operations and their order are the same in both forms, and the tests compare the
forms bit for bit (`the_features_are_the_first_ones_bit_for_bit`, `the_descriptor_rule_is_the_first_one_bit_for_bit`).
A change of either file has to keep those tests: the rows the estimator gets must not depend on the processor.
`cargo test --release -p srif-sift -- --ignored --nocapture timing` prints the times of an image and of a pair.

Not the same numbers as OpenCV's SIFT (the scale space is built with the same parameters, but the arithmetic is
this crate's own); positions are pixel centres of the image given (the first pixel's centre is 0, 0).
