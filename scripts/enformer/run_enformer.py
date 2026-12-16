#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
os.environ['PYTORCH_CUDA_ALLOC_CONF'] = 'expandable_segments:True'

import argparse
from typing import Callable, List, Tuple, Optional, Dict

from enformer_pytorch import from_pretrained
import torch
import pandas as pd
import pathlib
import numpy as np

import enformer_utils_updated as efut
from Alphabet_seq_enc import Alphabet_N_seq_enc
from enformer_safe_gamma import apply_safe_gamma_patch

# ============================================================
# Which transformer layers to capture embeddings from
# ============================================================

# You can change this list if you want to experiment with other layers.
EMBEDDING_LAYER_NAMES = [
    "transformer.0",   # early
    "transformer.5",   # middle
    "transformer.10",  # late / final block
]

# ============================================================
# Hooks to capture embeddings from multiple layers
# ============================================================

class ActivationCatcher:
    def __init__(self, name: str):
        self.name = name
        self.tensor: Optional[torch.Tensor] = None

    def __call__(self, module, inp, out):
        # store last forward output for this layer
        self.tensor = out.detach()

def register_embedding_hooks(enformer, layer_names: List[str]):
    """
    Register forward hooks on the specified modules.

    Returns:
        hook_handles: dict[layer_name -> handle]
        emb_catchers: dict[layer_name -> ActivationCatcher]
    """
    named = dict(enformer.named_modules())
    hook_handles: Dict[str, torch.utils.hooks.RemovableHandle] = {}
    emb_catchers: Dict[str, ActivationCatcher] = {}

    for lname in layer_names:
        if lname not in named:
            raise RuntimeError(f"Layer '{lname}' not found in enformer.named_modules().")

        catcher = ActivationCatcher(lname)
        handle = named[lname].register_forward_hook(catcher)
        hook_handles[lname] = handle
        emb_catchers[lname] = catcher
        print(f"[hook] registered on module: {lname}")

    return hook_handles, emb_catchers

# ============================================================
# Core sequence → Enformer input
# ============================================================

def process_batch(
    batch: pd.DataFrame,
    chrom_path: pathlib.Path,
    one_hot_encoder: Callable[[str], np.ndarray]
) -> Tuple[List[np.ndarray], List[str]]:

    enformer_inputs: List[np.ndarray] = []
    mut_ids_cur_batch: List[str] = []

    for _, row in batch.iterrows():
        mut_id, m_chrm, var_type, tid, ref_allele, mut_allele, start_position, end_position = row[
            ['mut_id', 'Chromosome', 'Variant_Type', 'Transcript stable ID',
             'ref_allele', 'mut_allele', 'Start_Position', 'End_Position']
        ]

        # Enformer intervals calculation
        rel_sp = efut.Enformer_input_len // 2 - 1 + efut.Enformer_input_len % 2
        m_chrm_file = chrom_path / efut.get_chrm_file_name(m_chrm[3:])
        predt_start, predt_end, m_interval, in_m_start_pos, in_m_end_pos, ex_m_interval = \
            efut.enformer_intervals(start_position, m_chrm)

        if predt_start == -1:
            print(f"[{mut_id}] mutation start pos too close to chromosome start, skipping")
            continue

        # Reference sequence
        ref_seq_p = efut.pull_fasta_sequence(str(m_chrm_file), in_m_start_pos, in_m_end_pos).upper()
        if len(ref_seq_p) != efut.Enformer_input_len:
            print(f"[{mut_id}] ref seq size != Enformer_input_len, skipping")
            continue

        rel_ep = rel_sp + (end_position - start_position)  # mutation end position in ref_seq_p
        if var_type != 'INS' and ref_seq_p[rel_sp:rel_sp + len(ref_allele)] != ref_allele:
            print(f"[{mut_id}] reference allele mismatch, skipping")
            continue

        # Generate Enformer input for both strands (reference and mutated)
        enformer_input_single_var = efut.get_enformer_input_both_strands(
            ref_seq_p, var_type, rel_sp, rel_ep, mut_allele,
            in_m_end_pos, m_chrm_file, one_hot_encoder
        )
        enformer_inputs.append(enformer_input_single_var)
        mut_ids_cur_batch.append(mut_id)

    return enformer_inputs, mut_ids_cur_batch

# ============================================================
# Track feature helpers
# ============================================================

def transform_CAGE_output_torch(x: torch.Tensor) -> torch.Tensor:
    """GPU-compatible version of CAGE transformation"""
    return torch.log10(1.0 + x)

def aggregate_track_features_batched(
    pred_tensor: torch.Tensor,
    mut_ids: List[str],
    mut_bin: int,
    window: int,
    cage_track_indexes: Optional[List[int]] = None,
) -> List[Dict[str, np.ndarray]]:
    """
    Aggregate Enformer track predictions into compact per-variant features.

    pred_tensor: [B, 896, n_tracks] for a batch,
                 where B = 4 * num_variants (ref/mut × fwd/rev).
    For each variant, we return:
        {
            "tracks_ref": np.ndarray [n_tracks],
            "tracks_mut": np.ndarray [n_tracks]
        }
    with:
      - log10(1+x) applied to CAGE tracks
      - averaged across strands
      - summed over a central window around mut_bin
    """
    num_sequences, seq_len, n_tracks = pred_tensor.shape
    assert mut_bin - window >= 0, "mut_bin - window must be >= 0"
    assert seq_len >= mut_bin + window + 1, "mut_bin/window exceed sequence length"
    assert num_sequences % 4 == 0, "Batch size must be multiple of 4 (ref/mut × fwd/rev)"

    num_variants = num_sequences // 4

    # reshape: [N, 4, 896, n_tracks]
    pred_reshaped = pred_tensor.reshape(num_variants, 4, seq_len, n_tracks)

    # log-transform CAGE tracks in-place
    if cage_track_indexes:
        pred_reshaped[..., cage_track_indexes] = transform_CAGE_output_torch(
            pred_reshaped[..., cage_track_indexes]
        )

    ref_forward = pred_reshaped[:, 0]  # [N, L, T]
    mut_forward = pred_reshaped[:, 1]
    ref_reverse = pred_reshaped[:, 2]
    mut_reverse = pred_reshaped[:, 3]

    window_slice = slice(mut_bin - window, mut_bin + window + 1)

    # average across strands first, then sum across the central window
    ref_avg = 0.5 * (ref_forward[:, window_slice, :] + ref_reverse[:, window_slice, :])  # [N, W, T]
    mut_avg = 0.5 * (mut_forward[:, window_slice, :] + mut_reverse[:, window_slice, :])  # [N, W, T]

    ref_features = ref_avg.sum(dim=1).to(torch.float32)  # [N, T]
    mut_features = mut_avg.sum(dim=1).to(torch.float32)  # [N, T]

    per_variant_tracks: List[Dict[str, np.ndarray]] = []
    for i in range(num_variants):
        per_variant_tracks.append({
            "tracks_ref": ref_features[i].cpu().numpy(),
            "tracks_mut": mut_features[i].cpu().numpy(),
        })

    return per_variant_tracks

# ============================================================
# Embedding feature helpers (multi-layer, central window, WT & MUT only)
# ============================================================

def aggregate_multi_layer_embeddings(
    layer_embs: Dict[str, torch.Tensor],
    mut_ids: List[str],
    mut_bin: int,
    window: int,
) -> List[Dict[str, np.ndarray]]:
    """
    Convert multi-layer embedding tensors into per-variant central pooled embeddings.

    layer_embs: dict[layer_name -> tensor [B, L, D]],
                where B = 4 * num_variants (ref/mut × fwd/rev).
    For each variant we return a dict with keys like:
        "<layer_key>_wt"  -> [D]
        "<layer_key>_mut" -> [D]
    where layer_key = layer_name with '.' replaced by '_'.
    """
    if not layer_embs:
        return []

    first = next(iter(layer_embs.values()))
    B, L, D = first.shape
    assert B % 4 == 0, "Embedding batch must be multiple of 4 (ref/mut × fwd/rev)"
    assert mut_bin - window >= 0, "mut_bin - window must be >= 0"
    assert L >= mut_bin + window + 1, "mut_bin/window exceed embedding length"

    sl = slice(mut_bin - window, mut_bin + window + 1)

    num_variants = B // 4
    per_variant_embs: List[Dict[str, np.ndarray]] = [dict() for _ in range(num_variants)]

    for lname, emb in layer_embs.items():
        # shape check
        if emb.shape != (B, L, D):
            raise RuntimeError(
                f"Embedding tensor for layer '{lname}' has inconsistent shape: {emb.shape}, "
                f"expected {(B, L, D)}"
            )

        emb_reshaped = emb.reshape(num_variants, 4, L, D)

        ref_fwd = emb_reshaped[:, 0]  # [N, L, D]
        mut_fwd = emb_reshaped[:, 1]
        ref_rev = emb_reshaped[:, 2]
        mut_rev = emb_reshaped[:, 3]

        # combine strands, then pool central window across bins -> [N, D]
        wt_all = 0.5 * (ref_fwd[:, sl, :] + ref_rev[:, sl, :]).mean(dim=1)   # [N, D]
        mut_all = 0.5 * (mut_fwd[:, sl, :] + mut_rev[:, sl, :]).mean(dim=1)  # [N, D]

        wt_all = wt_all.to(torch.float32)
        mut_all = wt_all.new_tensor(mut_all).to(torch.float32) if not isinstance(mut_all, torch.Tensor) else mut_all.to(torch.float32)

        # (simpler/clearer: both are already tensors; ensure float32)
        mut_all = mut_all.to(torch.float32)

        layer_key = lname.replace(".", "_")

        for i in range(num_variants):
            per_variant_embs[i][f"{layer_key}_wt"] = wt_all[i].cpu().numpy()
            per_variant_embs[i][f"{layer_key}_mut"] = mut_all[i].cpu().numpy()

    return per_variant_embs

# (tiny fix: simpler version without the odd new_tensor line)
def aggregate_multi_layer_embeddings(
    layer_embs: Dict[str, torch.Tensor],
    mut_ids: List[str],
    mut_bin: int,
    window: int,
) -> List[Dict[str, np.ndarray]]:
    if not layer_embs:
        return []

    first = next(iter(layer_embs.values()))
    B, L, D = first.shape
    assert B % 4 == 0, "Embedding batch must be multiple of 4 (ref/mut × fwd/rev)"
    assert mut_bin - window >= 0, "mut_bin - window must be >= 0"
    assert L >= mut_bin + window + 1, "mut_bin/window exceed embedding length"

    sl = slice(mut_bin - window, mut_bin + window + 1)

    num_variants = B // 4
    per_variant_embs: List[Dict[str, np.ndarray]] = [dict() for _ in range(num_variants)]

    for lname, emb in layer_embs.items():
        if emb.shape != (B, L, D):
            raise RuntimeError(
                f"Embedding tensor for layer '{lname}' has inconsistent shape: {emb.shape}, "
                f"expected {(B, L, D)}"
            )

        emb_reshaped = emb.reshape(num_variants, 4, L, D)

        ref_fwd = emb_reshaped[:, 0]
        mut_fwd = emb_reshaped[:, 1]
        ref_rev = emb_reshaped[:, 2]
        mut_rev = emb_reshaped[:, 3]

        wt_all = 0.5 * (ref_fwd[:, sl, :] + ref_rev[:, sl, :]).mean(dim=1)   # [N, D]
        mut_all = 0.5 * (mut_fwd[:, sl, :] + mut_rev[:, sl, :]).mean(dim=1)  # [N, D]

        wt_all = wt_all.to(torch.float32)
        mut_all = mut_all.to(torch.float32)

        layer_key = lname.replace(".", "_")

        for i in range(num_variants):
            per_variant_embs[i][f"{layer_key}_wt"] = wt_all[i].cpu().numpy()
            per_variant_embs[i][f"{layer_key}_mut"] = mut_all[i].cpu().numpy()

    return per_variant_embs

# ============================================================
# Main driver
# ============================================================

def process_all_variants_embeddings(
    variants_df: pd.DataFrame,
    output_dir: str,
    mut_bin: int = 448,
    metric_window: int = 2,
    batch_size: int = 3,
    mod_id: Optional[int] = None,
    mod_base: Optional[int] = None,
    genome_chr_dir: Optional[str] = None,
    mode: str = "embeddings",
    tracks_kwargs: Optional[Dict] = None,
) -> None:

    need_emb = mode in ("embeddings", "both")
    need_tracks = mode in ("tracks", "both")

    if need_tracks and tracks_kwargs is None:
        raise ValueError("tracks_kwargs must be provided when mode includes 'tracks'")

    if genome_chr_dir is None:
        raise ValueError("genome_chr_dir is required")
    chrom_path = pathlib.Path(genome_chr_dir)
    if not chrom_path.is_dir():
        raise FileNotFoundError(f"Chromosome FASTA directory not found: {chrom_path}")
    one_hot_encoder = Alphabet_N_seq_enc(
        alphabet='ACGT', non_char='N', non_char_val=0.0
    ).one_hot_enc_seq

    # Optional modulo split for parallelism
    variants_df = variants_df.reset_index(drop=True)
    if mod_id is not None and mod_base is not None:
        variants_df = variants_df[variants_df.index % mod_base == mod_id].copy()
        variants_df = variants_df.reset_index(drop=True)
        print(f"[mod split] Using mod_id={mod_id}, mod_base={mod_base}: {len(variants_df)} variants")

    # Load Enformer once
    apply_safe_gamma_patch()
    enformer = from_pretrained('EleutherAI/enformer-official-rough', use_tf_gamma=False)
    enformer = enformer.cuda()
    enformer.eval()
    torch.set_float32_matmul_precision('high')

    # Register embedding hooks if needed
    if need_emb:
        hook_handles, emb_catchers = register_embedding_hooks(enformer, EMBEDDING_LAYER_NAMES)
        print(f"Hooked layers: {list(emb_catchers.keys())}")
    else:
        hook_handles, emb_catchers = {}, {}

    os.makedirs(output_dir, exist_ok=True)
    log_file = os.path.join(output_dir, "failed_variants.txt")

    # Figure out which variants are already done (one file per mutation)
    existing_all = {
        f.replace('.npz', '')
        for f in os.listdir(output_dir)
        if f.endswith('.npz')
    }

    variants_df = variants_df[~variants_df['mut_id'].isin(existing_all)].copy()
    variants_df = variants_df.reset_index(drop=True)

    total_variants = len(variants_df)
    processed_variants = 0
    failed_variants: List[str] = []

    print(f"Total variants to process (after skipping existing): {len(variants_df)}")

    for batch_start in range(0, len(variants_df), batch_size):
        batch_df = variants_df.iloc[batch_start:batch_start + batch_size]

        try:
            enformer_input_array, mut_ids_cur_batch = process_batch(
                batch_df, chrom_path, one_hot_encoder
            )
            if not enformer_input_array:
                failed_variants.extend(batch_df['mut_id'].tolist())
                continue

            x = torch.tensor(
                np.concatenate(enformer_input_array, axis=0),
                dtype=torch.float32,
                device='cuda'
            )

            with torch.no_grad():
                preds = enformer(x, head='human')     # [B, 896, n_tracks]

            # Collect embeddings from all hooked layers
            layer_embs: Dict[str, torch.Tensor] = {}
            if need_emb:
                for lname, catcher in emb_catchers.items():
                    if catcher.tensor is None:
                        raise RuntimeError(f"Embedding hook for layer '{lname}' captured no tensor.")
                    layer_embs[lname] = catcher.tensor

            # Aggregate per-variant embeddings and/or tracks
            emb_per_variant: Optional[List[Dict[str, np.ndarray]]] = None
            tracks_per_variant: Optional[List[Dict[str, np.ndarray]]] = None

            if need_emb:
                emb_per_variant = aggregate_multi_layer_embeddings(
                    layer_embs=layer_embs,
                    mut_ids=mut_ids_cur_batch,
                    mut_bin=mut_bin,
                    window=metric_window,
                )

            if need_tracks:
                tracks_per_variant = aggregate_track_features_batched(
                    pred_tensor=preds,
                    mut_ids=mut_ids_cur_batch,
                    mut_bin=mut_bin,
                    window=metric_window,
                    cage_track_indexes=tracks_kwargs.get("cage_track_indexes"),
                )

            # Save one npz per mutation containing embeddings and/or tracks
            for i, mut_id in enumerate(mut_ids_cur_batch):
                payload: Dict[str, np.ndarray] = {}

                if emb_per_variant is not None:
                    payload.update(emb_per_variant[i])

                if tracks_per_variant is not None:
                    payload.update(tracks_per_variant[i])

                outp = os.path.join(output_dir, f"{mut_id}.npz")
                np.savez_compressed(outp, **payload)

            # Clear tensors & CUDA memory
            if need_emb:
                del x, preds, layer_embs
            else:
                del x, preds
            torch.cuda.empty_cache()

            # reset hook buffers
            if need_emb:
                for _, catcher in emb_catchers.items():
                    catcher.tensor = None

            processed_variants += len(mut_ids_cur_batch)
            if processed_variants % 100 == 0:
                print(f"Processed {processed_variants}/{total_variants} variants")

        except Exception as e:
            failed_variants.extend(batch_df['mut_id'].tolist())
            print(f"Error processing batch starting at {batch_start}: {str(e)}")
            torch.cuda.empty_cache()
            # reset hook buffers on error as well
            if need_emb:
                for _, catcher in emb_catchers.items():
                    catcher.tensor = None
            continue

    if failed_variants:
        with open(log_file, 'w') as f:
            f.write('\n').join(failed_variants)
        print(f"Failed variants logged to: {log_file}")

    # Remove hooks
    for h in hook_handles.values():
        h.remove()

    print(f"Processing complete. Total processed: {processed_variants}")

# ============================================================
# CLI entry point
# ============================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run Enformer and save embeddings and/or track features for variants."
    )
    parser.add_argument(
        "--variants_path",
        required=True,
        help="Path to variants CSV / pickle with a 'mut_id' and genomic columns."
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        help="Directory where output files will be written."
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=3,
        help="Variants per batch (each variant -> 4 sequences)."
    )
    parser.add_argument(
        "--mut_bin",
        type=int,
        default=448,
        help="Center bin index used for local pooling."
    )
    parser.add_argument(
        "--metric_window",
        type=int,
        default=2,
        help="Half-window size around mut_bin for pooling (±window)."
    )
    parser.add_argument(
        "--mod_id",
        type=int,
        default=None,
        help="Modulo id for parallel splitting (0..mod_base-1)."
    )
    parser.add_argument(
        "--mod_base",
        type=int,
        default=None,
        help="Modulo base for parallel splitting (e.g. 2 or 3)."
    )
    parser.add_argument(
        "--genome_chr_dir",
        type=pathlib.Path,
        required=True,
        help="Directory with chromosome FASTA files."
    )
    parser.add_argument(
        "--mode",
        choices=["embeddings", "tracks", "both"],
        default="embeddings",
        help="What to compute: trunk embeddings, track features, or both."
    )
    args = parser.parse_args()

    # Load variants (CSV or pickle)
    if args.variants_path.endswith(".csv"):
        variants_df = pd.read_csv(args.variants_path)
    elif args.variants_path.endswith(".pkl") or args.variants_path.endswith(".pickle"):
        variants_df = pd.read_pickle(args.variants_path)
    else:
        raise ValueError(f"Unsupported variants file type: {args.variants_path}")

    # Build kwargs for tracks (only if needed)
    tracks_kwargs = None
    if args.mode in ("tracks", "both"):
        df_tracks = pd.read_pickle(efut.Enformer_target_info_file)
        cage_indexes = df_tracks.query("track_type == 'CAGE'")['index'].tolist()
        tracks_kwargs = {
            "cage_track_indexes": cage_indexes,
        }

    process_all_variants_embeddings(
        variants_df=variants_df,
        output_dir=args.output_dir,
        mut_bin=args.mut_bin,
        metric_window=args.metric_window,
        batch_size=args.batch_size,
        mod_id=args.mod_id,
        mod_base=args.mod_base,
        genome_chr_dir=args.genome_chr_dir,
        mode=args.mode,
        tracks_kwargs=tracks_kwargs,
    )
