"""Foundation-model tile embeddings: UNI2-h (1536-d) and Virchow2 (2560-d), both gated on Hugging Face Hub
(requires a HUGGINGFACE_TOKEN with access granted to both model cards -- see the top-level README)."""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import timm
import torch
from PIL import Image
from timm.data import create_transform, resolve_data_config
from timm.layers import SwiGLUPacked

EMBEDDING_DIMS = {"virchow": 2560, "uni": 1536}


def _ensure_hf_token() -> None:
    try:
        from dotenv import load_dotenv

        load_dotenv()
    except ImportError:
        pass
    token = os.environ.get("HUGGINGFACE_TOKEN") or os.environ.get("HF_TOKEN")
    if token:
        os.environ.setdefault("HF_TOKEN", token)


def load_virchow2():
    _ensure_hf_token()
    model = timm.create_model("hf-hub:paige-ai/Virchow2", pretrained=True, mlp_layer=SwiGLUPacked, act_layer=torch.nn.SiLU)
    transform = create_transform(**resolve_data_config(model.pretrained_cfg, model=model))
    model.eval()
    return model, transform


def load_uni2h():
    _ensure_hf_token()
    timm_kwargs = {
        "img_size": 224, "patch_size": 14, "depth": 24, "num_heads": 24, "init_values": 1e-5, "embed_dim": 1536,
        "mlp_ratio": 2.66667 * 2, "num_classes": 0, "no_embed_class": True, "mlp_layer": SwiGLUPacked, "act_layer": torch.nn.SiLU,
        "reg_tokens": 8, "dynamic_img_size": True,
    }
    model = timm.create_model("hf-hub:MahmoodLab/UNI2-h", pretrained=True, **timm_kwargs)
    transform = create_transform(**resolve_data_config(model.pretrained_cfg, model=model))
    model.eval()
    return model, transform


def process_virchow_output(output: torch.Tensor) -> torch.Tensor:
    """Virchow2's own recommended pooling: concatenate the class token with the mean of the patch tokens
    (skipping the 4 register tokens). output: [batch, 261, 1280]."""
    class_token = output[:, 0:1]
    patch_tokens = output[:, 5:]
    pooled_patches = patch_tokens.mean(1)
    return torch.cat([class_token.squeeze(1), pooled_patches], dim=-1)


def embed_tiles(paths: list[str | Path], embedding: str = "uni", batch_size: int = 64, device: str | None = None, progress=None) -> np.ndarray:
    """Embed a list of tile image paths. Returns an (n_tiles, embedding_dim) float32 array in the same order as `paths`."""
    dev = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
    model, transform = (load_uni2h() if embedding == "uni" else load_virchow2())
    model = model.to(dev).eval()
    out = []
    for i in range(0, len(paths), batch_size):
        batch = torch.stack([transform(Image.open(p).convert("RGB")) for p in paths[i:i + batch_size]]).to(dev)
        with torch.no_grad(), torch.autocast("cuda", dtype=torch.float16, enabled=dev.type == "cuda"):
            o = model(batch)
            feat = o if embedding == "uni" else process_virchow_output(o)
        out.append(feat.float().cpu().numpy())
        if progress:
            progress(min(1.0, (i + batch_size) / len(paths)))
    del model
    if dev.type == "cuda":
        torch.cuda.empty_cache()
    return np.concatenate(out).astype(np.float32)
