# Wulver commands: uncapped no-floor fictive round (`2026-12-30`)

Chris asked for a new HPC round with the zero-score floors removed on the terms discussed on 29 December: UI hinge, DC hinge, and peak-asymmetry hinge. On 30 December he also asked to remove the scoring ceilings, then chose the fictive search first. Locomotion waits until this fictive round is done.

The next search loads `configs/score_ground_up_smooth_nofloor.json`:
- floors off: `ui_tol = 0`, `dc_tol = 0`, `asym_tol = 0`
- ceilings off: `ui_cap`, `dc_cap`, `stability_cap` = null
- otherwise the Phase 3c fictive setup: smooth UI, `×10`, `pop 100`, dithered mutation `0.5,1.0`, `300` generations

Historical configs stay in the repo so old rows can still be re-scored:
- fictive: `configs/score_ground_up_smooth.json`
- locomotion v2: `configs/score_locomotion_v2.json`

The code that understands `null` caps is on `cursor/remove-loss-caps-d8f4` until that branch is merged into `testing`. Sync from a checkout that has those changes.

Never overwrite an existing `results/` folder.

## Fictive, Phase 3c-style `×10` `pop 100`

```bash
# Mac: sync the uncapped scoring code and the fictive config
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/metrics.py src/score.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av configs/score_ground_up_smooth_nofloor.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
rsync -av run_de.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
rsync -av scripts/wulver_de.sh cba25@wulver.njit.edu:/project/diekman/cba25/doo/scripts/

# Wulver: confirm the config has floors and caps off, then submit
cd /project/diekman/cba25/doo && mkdir -p logs
grep -E '"ui_tol"|"dc_tol"|"asym_tol"|"ui_cap"|"dc_cap"|"stability_cap"|"ui_gate"' configs/score_ground_up_smooth_nofloor.json
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30 \
  --config configs/score_ground_up_smooth_nofloor.json --box 10 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0
```

When the run finishes, copy it back and check the finalist at 90 s:

```bash
rsync -av cba25@wulver.njit.edu:/project/diekman/cba25/doo/results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30/ \
  results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30/
```

## Locomotion, held until the fictive round is done

```bash
# Mac: sync code and the no-floor locomotion config
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/locomotion.py src/score.py src/metrics.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av configs/score_locomotion_v2_nofloor.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
rsync -av run_de.py run_de_body.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/
rsync -av scripts/wulver_de_body.sh cba25@wulver.njit.edu:/project/diekman/cba25/doo/scripts/

# Wulver
cd /project/diekman/cba25/doo && mkdir -p logs
sbatch --cpus-per-task=40 --mem-per-cpu=2000M --time=24:00:00 \
  scripts/wulver_de_body.sh results/de_loco_v2_nofloor_x10_pop40_cold_2026-12-30 \
  --config configs/score_locomotion_v2_nofloor.json --box 10 --pop 40 --mutation 0.5,1.0 --maxiter 150 --tol 0 --seed 2
```
