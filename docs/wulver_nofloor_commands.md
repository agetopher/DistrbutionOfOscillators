# Wulver commands: no-floor loss round (`2026-12-30`)

Chris asked for a new HPC round with the zero-score floors removed on the terms discussed on 29 December: UI hinge, DC hinge, and peak-asymmetry hinge. On 30 December he also asked to remove the scoring ceilings. The no-floor configs now set `ui_cap`, `dc_cap`, `stability_cap`, and locomotion `speed_cap` to null. P/A bands, frequency bands, the mid-body floor, and the drift gate are unchanged.

Historical configs stay in the repo so old rows can still be re-scored:
- fictive: `configs/score_ground_up_smooth.json`
- locomotion v2: `configs/score_locomotion_v2.json`

The next round should load one of:
- fictive: `configs/score_ground_up_smooth_nofloor.json`
- locomotion: `configs/score_locomotion_v2_nofloor.json`

Which of those two searches to run was not named. Do not submit until Chris picks. The commands below match the last comparable setup of each search.

Never overwrite an existing `results/` folder.

## Fictive, last comparable Phase 3c `×10` setup

```bash
# Mac: sync code and the no-floor fictive config
cd ~/Documents/NJIT/Research/DistributionOfOscillators/Code/DistrbutionOfOscillators
rsync -av src/metrics.py src/score.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/src/
rsync -av configs/score_ground_up_smooth_nofloor.json cba25@wulver.njit.edu:/project/diekman/cba25/doo/configs/
rsync -av run_de.py cba25@wulver.njit.edu:/project/diekman/cba25/doo/

# Wulver
cd /project/diekman/cba25/doo && mkdir -p logs
sbatch --cpus-per-task=40 --mem-per-cpu=1000M --time=24:00:00 \
  scripts/wulver_de.sh results/de_groundup_smooth_nofloor_x10_pop100_2026-12-30 \
  --config configs/score_ground_up_smooth_nofloor.json --box 10 --pop 100 --mutation 0.5,1.0 --maxiter 300 --tol 0
```

## Locomotion, last comparable v2 cold-start setup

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
