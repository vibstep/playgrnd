# Selecting the latents to keep: displacement of the points in bearing / inverse depth

Note of 2026-11-21. A proposal, **not implemented and not tested**. It concerns step 4 of the marginalization in
`experiments/msckf_curvature_cpp/causal/sliding_marg/real/fast.cpp` (`marginalizeOldestSq`, "new latents"); see
`FILTER.md`, section "The prior".

## Where the choice arises

When the oldest frame (the head) leaves the window, 45 variables have to go: the error state of the leaving head (15)
and the 30 latents the prior already carried. Eliminating them exactly would correlate every live point with every
other. The filter instead keeps 30 linear combinations of the 45 as the new latents and drops the other 15. The
question is which 30.

The 45 variables are first whitened to `z` (unit information from all the rows that involve them, everything else
held fixed). Each live point k then has prior rows

    Rl_k l_k + G_k z + (kept hub variables) - c_k

with `l_k` its lifted vector (13) in the new head. A 45 x 45 matrix `M = sum_k T_k' T_k` is built, and the 30
eigenvectors with the largest eigenvalues are kept. The variants differ in `T_k`:

| variant | `T_k` | the dropped part is smallest in |
|---|---|---|
| `SQRANK=1` (all runs so far) | `Rl_k' G_k` | information, in the units of the components of `l` |
| `SQRANK=0` | `G_k` | variance of the points relative to each point's own variance (sigmas) |
| this note | `D_k (Rl_k S_k)^+ G_k` | variance of the points in physical units (radians) |

## The proposed weighting

A point has three coordinates `f = (a, b, rho)` in the camera that hosts it at the head: two bearing coordinates in a
chart centred on the point (radians) and the inverse depth along the chart axis (1/m; the chart is re-centred at every
head change, so this is the inverse distance). `S_k = d l_k / d f_k` (13 x 3, `ellS`).

With the kept hub variables fixed, a change `dz` moves the optimum of the point by

    df_k = - L_k dz,      L_k = (Rl_k S_k)^+ G_k        (3 x 45)

The displacement is measured as an angle:

    D_k = diag(1, 1, B)        B = a reference baseline in metres

`B * d rho` is the parallax that the change of inverse depth produces in a view displaced sideways by `B`, so all
three components are what a later image sees of the displacement. Then

    M = sum_k L_k' D_k^2 L_k

and the eigenvectors of `M` are used exactly as now (strongest 30 kept, the others dropped the same way).

To first order the covariance of the points given the kept hub variables is (each point's own part) + `L L'`, and
dropping a direction removes its rank-one term. The sum of the dropped eigenvalues of `M` is therefore the correlated
variance of the points, in rad^2, that the truncated prior no longer has. The truncation always errs on the
over-confident side; this criterion makes that error smallest where the images are sensitive to it.

## Why inverse depth and not metres

The depth error in metres is `d rho / rho^2`. A point at 30 m known to 10 % counts 3 m, a point at 1 m a few
millimetres: in metres the 30 latents would be spent on the depths of far points, which no observation feels. In
bearing and inverse depth a far point counts through its bearing only, and a near point through both.

## To settle when implementing

- **Weakly determined depth.** `(Rl S)^+` grows without bound for a point whose prior rows barely fix its depth (few
  views, small baseline), and such points would take over `M`. Use a regularised inverse: add a weak prior on `rho`
  (the physical range of inverse depth) before inverting, or measure the point's uncertainty with its window
  observations included.
- **The baseline `B`.** It only sets the balance between bearing and depth. Candidates: the distance travelled across
  the window, or a constant of a few tenths of a metre.
- **Whitening.** `z` is whitened with the points held fixed, which gives the first-order statement above. Exact:
  weight by the covariance of `z` with the points free, `C = (I - sum_k G_k' P_k G_k)^-1` (`P_k` the projector on the
  range of `Rl_k S_k`), i.e. take the principal directions of `C^1/2 M C^1/2`. The dropped and kept subspaces must
  stay orthogonal in the present `z` for the rest of the step to hold.
- Suggested switch: `SQRANK=2`, in `gzBody`.

## What it does not cover

Dropping the directions `z_d` (columns `G_d`) adds to the prior the spurious cost

    1/2 | sum_k G_d,k' Rl_k dl_k |^2

where `dl_k` is the change of the lifted vector after the marginalization. All three variants weigh the points one by
one. But `l` also contains `rho` times the head's velocity, gravity direction and accelerometer bias: a later
correction of those moves every `l_k` together and the sum adds coherently over the points. That would be spurious
information on velocity, tilt and accelerometer bias. Derived from the code, not measured; a diagnostic that prints
this term at each marginalization, relative to what the prior holds on those states, should come before choosing
among the variants.

## Plan (proposed 2026-11-21, nothing run yet)

In this order; each step decides whether the next is worth doing.

1. **How much the truncation matters at all.** Existing switch: the latent count (`lift@r60`, `lift@r120` against
   `lift@r30`), same configuration otherwise (XG). With enough latents nothing is dropped, so this bounds what any
   selection criterion can gain. If the error does not move, stop here: the truncation is not the limiter.
2. **Diagnostic of the together-moving term.** At each marginalization print the spurious information that the
   dropped directions put on the head's velocity, tilt and accelerometer bias,
   `(sum_k G_d,k' Rl_k E_k)' (sum_k G_d,k' Rl_k E_k)` with `E_k = d l_k / d head` (`ellE`), relative to what the hub
   holds on those states (in sigmas of the hub). No change of behaviour. It tests whether the truncation can explain
   the over-confidence found on tilt and accelerometer bias (`FILTER.md`, "What is approximate").
3. **The criterion.** Compare, at 30 latents:
   - `SQRANK=1` (present);
   - `SQRANK=0` (sigmas; exists, never run on LaMAria);
   - `SQRANK=2`, this note (bearing / inverse depth), with the regularised inverse;
   - if step 2 shows the term is large: a criterion with it added, i.e. `M` plus
     `(sum_k T_k' Rl_k E_k) C_h (sum_k T_k' Rl_k E_k)'`-type term weighting the directions by the head change they
     would resist (`C_h`: expected later change of velocity, tilt, accelerometer bias).
4. **A second lever: what is done with the dropped part.** Now a dropped direction is replaced by its prediction from
   the kept hub variables, which removes its variance from the points. Alternative: give that variance back to each
   point as independent noise (each point's own variance stays right, only the correlation is lost). Not conservative
   for collective motions, so step 2 says how much to expect from it.

How to judge: error per 5 s window and ATE on R_01, R_03, R_05 (run-to-run spread is about 0.15 %, so one recording
decides nothing), plus the hub's reported sigmas of tilt and accelerometer bias (`PRISIG`) against the difference to
the batch (`tools/biasvsbatch.py`). All runs through `tools/memguard.sh`; more latents means larger hub and point
blocks, so `lift@r120` is first run alone on a short recording with memory watched.
