"""BitBIRCH over whole batches on the GPU. Run by the isolated nvMolKit interpreter.

Input and output are Arrow IPC streams: packed fingerprint rows in (one `row` of bytes per
molecule, bit-packed as `numpy.packbits` leaves them), one `label` per molecule out.

BitBIRCH assigns one molecule at a time, which on a GPU is a matrix-vector product per molecule.
Here a whole batch goes at once: the batch against every cluster centroid is one similarity matrix
(`crossTanimotoSimilarity`), every row of it that reaches the threshold joins its best cluster, and
the cluster features (N and the linear sum) are weighted with what that round gave them, as
BitBIRCH does one molecule at a time. What is left unassigned seeds new clusters — a greedy mutually-dissimilar subset of it, so a batch takes a few
rounds instead of one per molecule. Clusters keep moving between rounds, so the result stays close
to the sequential tree; it is not bit-identical to it, no more than bblean's multiround is.
"""
import sys


def _similarity(packed, other=None):
    """The similarity matrix as a torch tensor: nvMolKit hands back a result still being computed."""
    from nvmolkit.similarity import crossTanimotoSimilarity

    return crossTanimotoSimilarity(packed, other).torch()


def _centroids(counts, sums, device, torch):
    """The majority-vote centroid of every cluster, packed into int32 blocks on the device."""
    import numpy as np

    bits = (2 * sums >= counts[:, None]).astype(np.uint8)
    return torch.from_numpy(np.packbits(bits, axis=1).view(np.int32).copy()).to(device)


def main():
    import numpy as np
    import pyarrow as pa
    import torch

    if not torch.cuda.is_available() or torch.cuda.get_device_capability(0)[0] < 7:
        return 2
    threshold = float(sys.argv[sys.argv.index("--threshold") + 1]) if "--threshold" in sys.argv else 0.65
    if "--probe" in sys.argv:
        packed = torch.from_numpy(np.packbits(np.eye(2, 64, dtype=np.uint8), axis=1).view(np.int32).copy()).cuda()
        return 0 if float(_similarity(packed)[0, 0]) == 1.0 else 2  # noqa: PLR2004

    device = torch.device("cuda:0")
    counts = np.zeros(0, dtype=np.int64)
    sums = np.zeros((0, 0), dtype=np.int32)  # the linear sum of each cluster: per-bit member counts
    labels: list[np.ndarray] = []
    schema = pa.schema([("label", pa.int64())])
    with pa.ipc.open_stream(sys.stdin.buffer) as source, pa.ipc.new_stream(sys.stdout.buffer, schema) as sink:
        for batch in source:
            raw = np.frombuffer(b"".join(batch[0].to_pylist()), dtype=np.uint8).reshape(len(batch), -1)
            bits = np.unpackbits(raw, axis=1)
            if not sums.size:
                sums = np.zeros((0, bits.shape[1]), dtype=np.int32)
            packed = torch.from_numpy(raw.view(np.int32).copy()).to(device)
            mine = np.full(len(batch), -1, dtype=np.int64)
            pending = np.arange(len(batch))

            def weigh(rows):  # a cluster is worth what was put in it before the next round reads it
                for cluster in np.unique(mine[rows]):
                    counts[cluster] += int(np.count_nonzero(mine[rows] == cluster))
                    sums[cluster] += bits[rows[mine[rows] == cluster]].sum(axis=0, dtype=np.int32)

            while pending.size:
                if counts.size:
                    similarity = _similarity(packed[pending], _centroids(counts, sums, device, torch))
                    best = similarity.argmax(dim=1)
                    joins = (similarity.gather(1, best[:, None])[:, 0] >= threshold).cpu().numpy()
                    mine[pending[joins]] = best.cpu().numpy()[joins]
                    weigh(pending[joins])
                    pending = pending[~joins]
                if not pending.size:
                    break
                # Seed from what is left: rows that are not similar to one another either.
                among = _similarity(packed[pending]).cpu().numpy() if pending.size > 1 else np.zeros((1, 1))
                seeds: list[int] = []
                for at in range(pending.size):
                    if all(among[at, other] < threshold for other in seeds):
                        seeds.append(at)
                taken = pending[seeds]
                mine[taken] = np.arange(len(counts), len(counts) + taken.size)
                counts = np.concatenate([counts, np.zeros(taken.size, dtype=np.int64)])
                sums = np.vstack([sums, np.zeros((taken.size, bits.shape[1]), dtype=np.int32)])
                weigh(taken)
                pending = np.delete(pending, seeds)
            labels.append(mine)
        sink.write_batch(pa.record_batch([pa.array(np.concatenate(labels) if labels else np.zeros(0, np.int64))],
                                         schema=schema))
    return 0


if __name__ == "__main__":
    sys.exit(main())
