"""Search for polymers that meet the goal, with the same number of strings for every method.

random_pi1m         random picks from PI1M
generator_plain     the generator with no request, no learning
conditioning        the generator asked for the goal, no learning
loop                no request, but it learns from its own best polymers after every round
conditioning_loop   both
genetic             hand-written edits of the best polymers so far

Every string counts, usable or not. Only the steering model is used here. The judge model is
never loaded, and is run once on the finished searches. Can be stopped and resumed.
Run: python -m polyshield.loop test_version|mac_version arm seed
"""

import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
import torch

from . import config, generator, genetic, scoring
from .evaluate_generator import describe_all, measured_identities
from .label_pi1m import load_model
from .train_generator import LABELS, Data, load_polymers

LEARNERS = ("loop", "conditioning_loop")
ASKERS = ("conditioning", "conditioning_loop")


def request():
    ask = config.load()["generator"]["request"]
    return ask["hydrogen_mass_fraction"], ask["tg_c"]


def learn(model, chosen, reminders, asked, seed):
    """Train briefly on the chosen polymers, mixed with ordinary PI1M polymers as a reminder.

    When the goal is asked for, the chosen polymers are shown as answers to that request.
    Otherwise their labels are hidden, because the search never makes a request.
    """
    s, where = config.load()["loop"], model.symbol.weight.device
    chosen = chosen[chosen.smiles.map(model.vocabulary.knows)]
    table = pd.concat([chosen[["smiles", *LABELS]], reminders[["smiles", *LABELS]]], ignore_index=True)
    if asked:
        table.loc[: len(chosen) - 1, LABELS] = request()
    data, rng = Data(table, model.vocabulary, where), np.random.default_rng(seed)
    hide = config.load()["generator"]["condition_dropout"]
    optimiser = torch.optim.AdamW(model.parameters(), lr=s["learn_rate"],
                                  weight_decay=config.load()["generator"]["weight_decay"], betas=(0.9, 0.95))
    torch.manual_seed(int(rng.integers(2**31)))
    model.train()
    for _ in range(s["learn_passes"]):
        for rows in np.array_split(rng.permutation(len(table)), max(1, round(len(table) / s["learn_batch"]))):
            numbers, labels = data.take(rows)
            hidden = np.where(rows < len(chosen), not asked, rng.random(len(rows)) < hide)
            loss = model.loss(numbers, labels, torch.tensor(hidden, device=where))
            optimiser.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimiser.step()
    model.eval()


class Search:
    """One method with one seed. Finished rounds are read back from disk, so it can resume."""

    def __init__(self, version, arm, seed, folder=None):
        assert arm in config.load()["loop"]["arms"], arm
        self.version, self.arm, self.seed, self.s = version, arm, seed, config.load()["loop"]
        self.folder = folder or config.local_dir() / "loop" / version / f"{arm}_seed{seed}"
        self.folder.mkdir(parents=True, exist_ok=True)
        self.measured = measured_identities()
        self.done = [pd.read_csv(f) for f in sorted(self.folder.glob("round_*.csv"))]
        if arm == "random_pi1m":
            everything = pd.read_csv(config.data_path("pi1m")).SMILES
            pick = np.random.default_rng(seed).permutation(len(everything))
            self.picks = everything.iloc[pick[:self.s["rounds"] * self.s["samples_per_round"]]].tolist()
        elif arm == "genetic":
            self.start = load_polymers(config.load()["generator"][version]["parts"])[0]     # as the generator had
        else:
            self.saved = self.folder / "learned.pt"        # weights ready to write round `ready`
            trained = config.local_dir() / "generator" / f"{version}_seed{seed}" / "model.pt"
            self.model, extra = generator.load(self.saved if self.saved.exists() else trained)
            self.ready = extra.get("ready", 1)
            if arm in LEARNERS:
                self.start = load_polymers(config.load()["generator"][version]["parts"])[0]

    def best(self, extra=()):
        return scoring.choose(pd.concat([*extra, *self.done]), self.s["chosen"], self.measured)

    def write(self, number, count):
        """The strings for round `number`, counted from 1."""
        mix = [self.seed, number]
        if self.arm == "random_pi1m":
            return self.picks[(number - 1) * count:number * count]
        if self.arm == "genetic":
            return genetic.children(self.best([self.start]).smiles.tolist(), count, np.random.default_rng(mix))
        if self.arm in LEARNERS and number > self.ready:
            assert number == self.ready + 1
            chosen = self.best()
            reminders = self.start.sample(self.s["reminders"] * self.s["chosen"], random_state=np.random.default_rng(mix))
            learn(self.model, chosen, reminders, self.arm in ASKERS, mix)
            self.ready = number
            generator.save(self.model, self.saved, ready=number)
        return self.model.sample(count, request() if self.arm in ASKERS else None, seed=100_000 * (self.seed + 1) + number)

    def run(self, pool, steering, rounds=None, count=None, log=print):
        for number in range(len(self.done) + 1, (rounds or self.s["rounds"]) + 1):
            start = time.time()
            strings = self.write(number, count or self.s["samples_per_round"])
            wrote = time.time() - start
            table = describe_all(strings, pool, steering)
            table.to_csv(self.folder / f"round_{number:02d}.csv", index=False)
            self.done.append(table)
            best = self.best()
            log(f"{self.arm} seed {self.seed} round {number}: {table.smiles.notna().mean():.0%} usable, "
                f"{table.identity.dropna().nunique()} different, {len(best)} chosen so far, "
                f"median cautious Tg {best.cautious_tg_c.median():.0f} °C, "
                f"{(best.nearest_measured < config.load()['tg_model']['unfamiliar_similarity']).sum()} unfamiliar, "
                f"{wrote:.0f} s to write, {time.time() - start:.0f} s in all")
        return self.done


def main(version, arm, seed, workers=2):
    with Pool(workers) as pool:
        Search(version, arm, seed).run(pool, load_model("steering"), log=lambda m: print(m, flush=True))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
