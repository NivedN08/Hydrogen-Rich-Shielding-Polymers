"""Train the generator on labelled PI1M polymers. Can be stopped and resumed.

Run: python -m polyshield.train_generator test_version|mac_version [seed]
"""

import json
import sys
import time

import numpy as np
import pandas as pd
import torch

from . import config
from .generator import Generator, device, save
from .label_pi1m import folders
from .tokens import Vocabulary, split

LABELS = ["hydrogen_mass_fraction", "tg_steering_c"]


def load_polymers(parts):
    """Training and validation polymers. Each polymer appears once, in only one of the two."""
    settings = config.load()["generator"]
    files = [folders()[0] / f"{i:03d}.csv" for i in range(parts)]
    table = pd.concat([pd.read_csv(f) for f in files], ignore_index=True).drop_duplicates("identity")
    table = table[table.smiles.map(lambda s: len(split(s))) <= settings["max_tokens"]]
    held = settings["validation_polymers"]
    valid, train = table.iloc[:held], table.iloc[held:]      # rows are already in random order
    vocabulary = Vocabulary.from_smiles(train.smiles)
    return train, valid[valid.smiles.map(vocabulary.knows)], vocabulary


def batches(lengths, size, rng):
    """Random batches of similar-length strings, so little time is spent on padding."""
    order = rng.permutation(len(lengths))
    chunks = [order[i:i + 50 * size] for i in range(0, len(order), 50 * size)]
    made = [part for c in chunks for part in np.array_split(
        c[np.argsort(lengths[c], kind="stable")], max(1, round(len(c) / size)))]
    return [made[i] for i in rng.permutation(len(made))]


class Data:
    def __init__(self, table, vocabulary, where):
        rows = [vocabulary.encode(s) for s in table.smiles]
        self.lengths = np.array([len(r) for r in rows])
        self.numbers = torch.zeros(len(rows), self.lengths.max(), dtype=torch.long)
        for i, r in enumerate(rows):
            self.numbers[i, :len(r)] = torch.tensor(r)
        self.labels = torch.tensor(table[LABELS].to_numpy(np.float32))
        self.where = where

    def take(self, rows):
        width = self.lengths[rows].max()
        return self.numbers[rows][:, :width].to(self.where), self.labels[rows].to(self.where)


@torch.no_grad()
def validation_loss(model, data, hide, size=500):
    model.eval()
    total = weight = 0.0
    for rows in np.array_split(np.argsort(data.lengths), max(1, len(data.lengths) // size)):
        numbers, labels = data.take(rows)
        symbols = float((data.lengths[rows] - 1).sum())
        total += model.loss(numbers, labels, torch.full((len(rows),), hide, device=data.where)).item() * symbols
        weight += symbols
    return total / weight


def train(version, seed=0, where=None, log=print):
    settings = config.load()["generator"]
    plan, where = settings[version], where or device()
    folder = config.local_dir() / "generator" / f"{version}_seed{seed}"
    folder.mkdir(parents=True, exist_ok=True)
    checkpoint = folder / "progress.pt"

    table, held, vocabulary = load_polymers(plan["parts"])
    data, check = Data(table, vocabulary, where), Data(held, vocabulary, where)
    torch.manual_seed(seed)
    model = Generator(vocabulary, table[LABELS].mean().tolist(), table[LABELS].std().tolist()).to(where)
    optimiser = torch.optim.AdamW(model.parameters(), lr=settings["learning_rate"],
                                  weight_decay=settings["weight_decay"], betas=(0.9, 0.95))
    steps = plan["passes"] * len(batches(data.lengths, settings["batch"], np.random.default_rng(0)))
    warm = settings["warmup_steps"]
    schedule = torch.optim.lr_scheduler.LambdaLR(optimiser, lambda s: min(
        (s + 1) / warm, 0.05 + 0.95 * 0.5 * (1 + np.cos(np.pi * min(1.0, s / steps)))))
    history, first = [], 0
    if checkpoint.exists():
        saved = torch.load(checkpoint, map_location="cpu", weights_only=False)
        model.load_state_dict(saved["weights"])
        optimiser.load_state_dict(saved["optimiser"])
        schedule.load_state_dict(saved["schedule"])
        history, first = saved["history"], len(saved["history"])
    log(f"{len(table)} training and {len(held)} validation polymers, {len(vocabulary)} symbols, "
        f"{sum(p.numel() for p in model.parameters()):,} parameters, {steps} steps, on {where}")

    for epoch in range(first, plan["passes"]):
        rng = np.random.default_rng([seed, epoch])        # so a resumed run repeats the same pass
        torch.manual_seed(seed * 1000 + epoch)
        model.train()
        start, losses = time.time(), []
        for i, rows in enumerate(batches(data.lengths, settings["batch"], rng)):
            numbers, labels = data.take(rows)
            hidden = torch.tensor(rng.random(len(rows)) < settings["condition_dropout"], device=where)
            loss = model.loss(numbers, labels, hidden)
            optimiser.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optimiser.step()
            schedule.step()
            losses.append(loss.detach())
            if i % 100 == 99:
                log(f"  pass {epoch + 1} step {i + 1}: loss {torch.stack(losses[-100:]).mean().item():.3f}, "
                    f"{(i + 1) * settings['batch'] / (time.time() - start):.0f} polymers/s")
        history.append({"pass": epoch + 1, "train_loss": torch.stack(losses).mean().item(),
                        "validation_loss": validation_loss(model, check, False),
                        "validation_loss_no_request": validation_loss(model, check, True),
                        "seconds": time.time() - start})
        log(json.dumps(history[-1]))
        torch.save({"weights": model.state_dict(), "optimiser": optimiser.state_dict(),
                    "schedule": schedule.state_dict(), "history": history}, checkpoint)
    save(model, folder / "model.pt", version=version, seed=seed, history=history,
         training_polymers=len(table))
    checkpoint.unlink(missing_ok=True)
    return folder / "model.pt"


if __name__ == "__main__":
    print(train(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0, log=lambda m: print(m, flush=True)))
