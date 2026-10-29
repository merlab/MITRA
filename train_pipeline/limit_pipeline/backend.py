"""Device selection and reproducible seeding."""
from __future__ import annotations

import logging
import random

import numpy as np
import torch

logger = logging.getLogger(__name__)

try:
    import cuml  # noqa: F401

    HAS_CUML = True
except ImportError:
    HAS_CUML = False


def cuda_available() -> bool:
    return bool(torch.cuda.is_available())


def get_torch_device(prefer_gpu: bool = True) -> torch.device:
    if prefer_gpu and cuda_available():
        return torch.device("cuda")
    return torch.device("cpu")


def seed_everything(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if cuda_available():
        torch.cuda.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
        torch.backends.cudnn.benchmark = False
        torch.backends.cudnn.deterministic = True


def report_compute_backend() -> dict:
    info = {"torch_cuda": cuda_available(), "device": str(get_torch_device()), "cuml": HAS_CUML}
    if cuda_available():
        info["gpu_name"] = torch.cuda.get_device_name(0)
    logger.info("Compute backend: device=%s%s, cuML=%s", info["device"], f" ({info['gpu_name']})" if "gpu_name" in info else "",
                "yes" if HAS_CUML else "no (CPU fallback for UMAP/t-SNE/GMM)")
    return info
