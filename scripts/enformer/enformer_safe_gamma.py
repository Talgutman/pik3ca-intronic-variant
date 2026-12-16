"""Compatibility patch for Enformer's gamma positional features on current GPUs."""

from __future__ import annotations


def apply_safe_gamma_patch(verbose: bool = True) -> bool:
    """Patch enformer-pytorch to avoid a failing CUDA ``torch.lgamma`` call.

    On the current cluster stack, ``torch.lgamma`` on CUDA tensors can fail with
    ``CUDA driver error: invalid argument``. Enformer uses it only for the small
    static normalization term in its gamma positional features. Computing that
    term on CPU and moving it back to the model device preserves the calculation
    while avoiding the broken CUDA kernel.

    Returns True if the patch was newly applied and False if it was already active.
    """
    import torch
    import enformer_pytorch.modeling_enformer as modeling_enformer

    current = modeling_enformer.gamma_pdf
    if getattr(current, "_safe_lgamma_patch", False):
        return False

    original_gamma_pdf = current

    def gamma_pdf_safe(
        x: torch.Tensor, concentration: torch.Tensor, rate: torch.Tensor
    ) -> torch.Tensor:
        log_unnormalized_prob = torch.xlogy(concentration - 1.0, x) - rate * x
        lgamma_cpu = torch.lgamma(concentration.detach().cpu()).to(
            device=concentration.device,
            dtype=concentration.dtype,
        )
        log_normalization = lgamma_cpu - concentration * torch.log(rate)
        return torch.exp(log_unnormalized_prob - log_normalization)

    gamma_pdf_safe._safe_lgamma_patch = True  # type: ignore[attr-defined]
    gamma_pdf_safe._original_gamma_pdf = original_gamma_pdf  # type: ignore[attr-defined]
    modeling_enformer.gamma_pdf = gamma_pdf_safe
    if verbose:
        print("[enformer_safe_gamma] patched enformer_pytorch.modeling_enformer.gamma_pdf")
    return True
