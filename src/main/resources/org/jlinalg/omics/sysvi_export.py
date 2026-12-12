"""Export a trained scvi-tools SysVI posterior-mean network for OmicsMatic."""
import json
from pathlib import Path

import h5py
import numpy as np
from torch import nn


def export_encoder(model, path):
    """Write a self-contained evaluation-mode network. All weight arrays are float32."""
    import scvi
    from scvi import REGISTRY_KEYS as keys
    from scvi.external import SysVI

    if not isinstance(model, SysVI) or not model.is_trained_:
        raise ValueError("Supply a trained SysVI instance")
    path = Path(path)
    manager = model.adata_manager
    mod = model.module
    network = mod.encoder.decoder_y
    schema = dict(format="OmicsMatic-SysVI-mean-v1", scvi_version=scvi.__version__,
                  genes=list(map(str, model.adata.var_names)), covariates=[], operations=[])
    if len(set(schema["genes"])) != len(schema["genes"]):
        raise ValueError("Duplicate trained feature identifiers")
    binding = manager.data_registry[keys.X_KEY]
    schema["matrix"] = "X" if binding.attr_name == "X" else "layers/" + binding.attr_key
    arrays = {}

    def tensor(t):
        name = "w" + str(len(arrays))
        v = t.detach().cpu().numpy()
        if v.dtype != np.float32 or not np.isfinite(v).all():
            raise ValueError("Export requires finite float32 checkpoint weights")
        arrays[name] = v
        return name

    def category(name, mapping, embedding=None):
        values = list(map(str, mapping))
        if len(set(values)) != len(values):
            raise ValueError(f"Category labels in {name} have ambiguous string representations")
        cov = dict(name=str(name), kind="onehot", levels=values)
        if embedding is not None:
            cov.update(kind="embedding", weight=tensor(embedding.weight))
        schema["covariates"].append(cov)

    if keys.CONT_COVS_KEY in manager.data_registry:
        for name in manager.get_state_registry(keys.CONT_COVS_KEY)["columns"]:
            schema["covariates"].append(dict(kind="continuous", name=str(name)))
    cat_lists = []
    if keys.CAT_COVS_KEY in manager.data_registry:
        cats = manager.get_state_registry(keys.CAT_COVS_KEY)
        for i, name in enumerate(cats["field_keys"]):
            mapping = cats["mappings"][name]
            if mod.embed_categorical_covariates:
                category(name, mapping, mod.get_embedding("cov" + str(i)))
            else:
                cat_lists.append((name, mapping))
    batch = manager.get_state_registry(keys.BATCH_KEY)
    onehot = [(batch["original_key"], batch["categorical_mapping"]), *cat_lists]
    if list(network.n_cat_list) != [len(m) if len(m) > 1 else 0 for _, m in onehot]:
        raise ValueError("Categorical dimensions differ from the trained SysVI registry")
    for name, mapping in onehot:
        category(name, mapping)
    ops = schema["operations"]
    for i, block in enumerate(network.fc_layers):
        for layer in block:
            if layer is None or isinstance(layer, (nn.Identity, nn.Dropout)):
                continue
            if isinstance(layer, nn.Linear):
                ops.append(dict(type="linear", weight=tensor(layer.weight),
                                bias=None if layer.bias is None else tensor(layer.bias),
                                cov=bool(network.inject_into_layer(i))))
            elif isinstance(layer, nn.BatchNorm1d):
                if layer.running_mean is None or layer.running_var is None:
                    raise ValueError("BatchNorm without running statistics cannot be exported for per-cell inference")
                ops.append(dict(type="batch_norm", mean=tensor(layer.running_mean), var=tensor(layer.running_var),
                                weight=tensor(layer.weight) if layer.affine else None, bias=tensor(layer.bias) if layer.affine else None,
                                eps=layer.eps))
            elif isinstance(layer, nn.LayerNorm):
                ops.append(dict(type="layer_norm", width=layer.normalized_shape[0], eps=layer.eps,
                                weight=tensor(layer.weight) if layer.elementwise_affine else None,
                                bias=tensor(layer.bias) if layer.bias is not None else None))
            elif isinstance(layer, nn.ReLU):
                ops.append(dict(type="relu"))
            elif isinstance(layer, nn.LeakyReLU):
                ops.append(dict(type="leaky_relu", slope=layer.negative_slope))
            elif isinstance(layer, nn.ELU):
                ops.append(dict(type="elu", alpha=layer.alpha))
            else:
                raise ValueError("Unsupported fitted encoder layer " + type(layer).__qualname__)
    mean = mod.encoder.mean_encoder
    ops.append(dict(type="linear", weight=tensor(mean.weight), bias=tensor(mean.bias), cov=False))
    schema["latent_dimensions"] = mean.out_features
    with h5py.File(path, "x") as h:
        h.create_dataset("schema", data=np.frombuffer(json.dumps(schema, ensure_ascii=False, allow_nan=False).encode("utf-8"), dtype="int8"))
        for name, data in arrays.items():
            h.create_dataset(name, data=np.asarray(data, dtype="<f4"))
