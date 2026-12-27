"""Download the comet cutouts and two comparison cutouts for each."""
import json

from pipeline import irsa

CHOSEN = ["2025W50_2A_0712_1", "2025W50_2A_0712_2", "2025W50_2A_0712_3", "2025W50_2A_0712_4",
          "2025W50_2A_0698_4", "2025W33_1B_0599_1"]


def size(obs):
    """Cutout width in degrees. The December field has few stars, so go wider."""
    return 0.5 if obs["obs_id"].startswith("2025W50") else 0.25


def load_candidates():
    c = {o["obs_id"]: o for o in json.load(open("data/raw/phase1_candidates.json"))}
    return [c[k] for k in CHOSEN]


if __name__ == "__main__":
    jobs = [(u, o["ra"], o["dec"], size(o)) for o in load_candidates()
            for u in [o["url"]] + [r["url"] for r in o["refs"][:2]]]
    paths = irsa.download_many(jobs, workers=6)
    print(len(paths), "cutouts,", round(sum(p.stat().st_size for p in paths) / 1e6), "MB")
