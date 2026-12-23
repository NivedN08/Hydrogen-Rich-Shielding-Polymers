"""A small GPT that writes polymer repeat units, one chemical symbol at a time.

It can be asked for a hydrogen content and a Tg. During training these two labels are
sometimes hidden, so the same model can also run with no request at all.
"""

import torch
from torch import nn
from torch.nn import functional as F

from . import config
from .tokens import Vocabulary


def device():
    if torch.cuda.is_available():
        return "cuda"
    return "mps" if torch.backends.mps.is_available() else "cpu"


class Block(nn.Module):
    def __init__(self, width, heads, dropout):
        super().__init__()
        self.heads, self.dropout = heads, dropout
        self.before_attention, self.before_mlp = nn.LayerNorm(width), nn.LayerNorm(width)
        self.query_key_value, self.out = nn.Linear(width, 3 * width), nn.Linear(width, width)
        self.mlp = nn.Sequential(nn.Linear(width, 4 * width), nn.GELU(), nn.Linear(4 * width, width))
        self.drop = nn.Dropout(dropout)

    def forward(self, x, past=None):
        n, length, width = x.shape
        q, k, v = (t.view(n, length, self.heads, -1).transpose(1, 2)
                   for t in self.query_key_value(self.before_attention(x)).chunk(3, dim=-1))
        if past is not None:
            k, v = torch.cat([past[0], k], 2), torch.cat([past[1], v], 2)
        y = F.scaled_dot_product_attention(q, k, v, is_causal=past is None,
                                           dropout_p=self.dropout if self.training else 0.0)
        x = x + self.drop(self.out(y.transpose(1, 2).reshape(n, length, width)))
        return x + self.drop(self.mlp(self.before_mlp(x))), (k, v)


class Generator(nn.Module):
    def __init__(self, vocabulary, centre, spread):
        """`centre` and `spread` are the training mean and standard deviation of the two labels."""
        super().__init__()
        s = config.load()["generator"]
        self.vocabulary, self.max_tokens = vocabulary, s["max_tokens"]
        self.symbol = nn.Embedding(len(vocabulary), s["width"], padding_idx=vocabulary.pad)
        self.place = nn.Embedding(s["max_tokens"] + 3, s["width"])
        self.request = nn.Sequential(nn.Linear(2, s["width"]), nn.GELU(), nn.Linear(s["width"], s["width"]))
        self.no_request = nn.Parameter(torch.zeros(s["width"]))
        self.drop = nn.Dropout(s["dropout"])
        self.blocks = nn.ModuleList(Block(s["width"], s["heads"], s["dropout"]) for _ in range(s["layers"]))
        self.last = nn.LayerNorm(s["width"])
        self.register_buffer("centre", torch.as_tensor(centre, dtype=torch.float32))
        self.register_buffer("spread", torch.as_tensor(spread, dtype=torch.float32))
        self.apply(self._start_small)

    @staticmethod
    def _start_small(part):
        if isinstance(part, (nn.Linear, nn.Embedding)):
            nn.init.normal_(part.weight, std=0.02)
        if isinstance(part, nn.Linear):
            nn.init.zeros_(part.bias)

    def _first(self, labels, hidden):
        asked = self.request((labels - self.centre) / self.spread)
        return torch.where(hidden[:, None], self.no_request, asked)[:, None]

    def _score(self, x):
        return self.last(x) @ self.symbol.weight.T

    def forward(self, numbers, labels, hidden):
        """Scores for the next symbol at every position. `hidden` marks rows with no request."""
        x = torch.cat([self._first(labels, hidden), self.symbol(numbers)], 1)
        x = self.drop(x + self.place.weight[:x.shape[1]])
        for block in self.blocks:
            x, _ = block(x)
        return self._score(x[:, 1:])

    def loss(self, numbers, labels, hidden):
        scores = self(numbers[:, :-1], labels, hidden)
        return F.cross_entropy(scores.flatten(0, 1), numbers[:, 1:].flatten(),
                               ignore_index=self.vocabulary.pad)

    @torch.no_grad()
    def sample(self, count, request=None, seed=0, batch=500):
        """Write `count` strings in order, with nothing redrawn or removed. None = never finished.

        `request` is (hydrogen mass fraction, Tg in °C), or None for no request.
        """
        self.eval()
        where = self.symbol.weight.device
        dice = torch.Generator(device="cpu").manual_seed(seed)
        temperature, written = config.load()["generator"]["temperature"], []
        while len(written) < count:
            n = min(batch, count - len(written))
            labels = torch.tensor([request or (0.0, 0.0)] * n, dtype=torch.float32, device=where)
            hidden = torch.full((n,), request is None, device=where)
            now = torch.full((n, 1), self.vocabulary.start, device=where)
            x = torch.cat([self._first(labels, hidden), self.symbol(now)], 1) + self.place.weight[:2]
            past, rows, done = [None] * len(self.blocks), [], torch.zeros(n, dtype=torch.bool)
            for step in range(self.max_tokens + 1):
                for i, block in enumerate(self.blocks):
                    x, past[i] = block(x, past[i])
                chance = (self._score(x[:, -1]) / temperature).float().cpu()
                chance[:, [self.vocabulary.pad, self.vocabulary.start]] = -torch.inf
                pick = torch.multinomial(chance.softmax(-1), 1, generator=dice)
                rows.append(pick)
                done |= pick[:, 0] == self.vocabulary.end
                if done.all():
                    break
                if step < self.max_tokens:
                    x = self.symbol(pick.to(where)) + self.place.weight[step + 2]
            written += [self.vocabulary.decode(r) for r in torch.cat(rows, 1).tolist()]
        return written


def save(model, path, **extra):
    torch.save({"weights": model.state_dict(), "symbols": model.vocabulary.symbols[3:], **extra}, path)


def load(path, where=None):
    saved = torch.load(path, map_location="cpu", weights_only=False)
    model = Generator(Vocabulary(saved["symbols"]), [0.0, 0.0], [1.0, 1.0])
    model.load_state_dict(saved["weights"])
    return model.to(where or device()), saved
