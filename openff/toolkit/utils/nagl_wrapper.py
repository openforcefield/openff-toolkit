import collections
import hashlib
import importlib
import pathlib
import threading
import warnings
from typing import TYPE_CHECKING

from openff.toolkit import Quantity, unit
from openff.toolkit.utils.base_wrapper import ToolkitWrapper
from openff.toolkit.utils.exceptions import (
    ToolkitUnavailableException,
)

if TYPE_CHECKING:
    from openff.nagl import GNNModel

    from openff.toolkit.topology.molecule import FrozenMolecule, Molecule


__all__ = ("NAGLToolkitWrapper",)


class NAGLToolkitWrapper(ToolkitWrapper):
    """NAGL toolkit wrapper for applying partial charges with a GCN model.

    :external+openff.nagl:doc:`index` computes partial charges directly from the
    molecular graph and independent of conformer coordinates using a Graph
    Convolutional Network. Loaded models are cached, up to eight per process."""

    #: Keep loaded models in a per-process cache. Set ``NAGLToolkitWrapper.cache_models = False`` to turn caching off
    #: everywhere (including in ``ForceField.create_interchange``), or set it on one instance to turn it off there.
    cache_models: bool = True
    # Loading a model costs hundreds of milliseconds and inference milliseconds, so loaded models are kept in a small
    # LRU cache shared by all instances, keyed on the SHA-256 of the model file and on torch's default dtype and
    # device, which loading depends on. A file replaced between hashing and loading could be cached under the old
    # hash; we accept that race. Cached models are never returned to callers.
    _model_cache_size = 8
    _model_cache: "collections.OrderedDict[tuple, GNNModel]" = collections.OrderedDict()
    _model_cache_lock = threading.Lock()  # held while loading, so concurrent misses load a model once

    @classmethod
    def _clear_model_cache(cls):
        with cls._model_cache_lock:
            cls._model_cache.clear()

    def _load_model(self, model_path: str) -> "GNNModel":
        """Return the NAGL model stored at ``model_path``, from the cache if ``self.cache_models``."""
        import torch
        from openff.nagl import GNNModel

        if not self.cache_models:
            return GNNModel.load(model_path, eval_mode=True)
        with open(model_path, "rb") as file:
            key = (hashlib.file_digest(file, "sha256").hexdigest(), torch.get_default_dtype(), torch.empty(0).device)
        cache = NAGLToolkitWrapper._model_cache
        with NAGLToolkitWrapper._model_cache_lock:
            if key not in cache:
                cache[key] = GNNModel.load(model_path, eval_mode=True)
                if len(cache) > self._model_cache_size:
                    cache.popitem(last=False)
            cache.move_to_end(key)
            return cache[key]

    _toolkit_name = "OpenFF NAGL"
    _toolkit_installation_instructions = (
        "See https://docs.openforcefield.org/projects/nagl/en/latest/installation.html"
    )
    try:
        from openff.nagl_models import list_available_nagl_models

        _supported_charge_methods = {pathlib.Path(path).name: dict() for path in list_available_nagl_models()}
    except ImportError:
        _supported_charge_methods = dict()

    def __init__(self):
        super().__init__()

        if not self.is_available():
            raise ToolkitUnavailableException(
                f"The required toolkit {self._toolkit_name} is not "
                f"available. {self._toolkit_installation_instructions}"
            )
        else:
            from openff.nagl import __version__ as nagl_version

            self._toolkit_version = nagl_version

    @classmethod
    def is_available(cls) -> bool:
        if cls._is_available is None:
            try:
                importlib.import_module("openff.nagl")
            except ImportError:
                cls._is_available = False
            else:
                cls._is_available = True
        return cls._is_available

    def assign_partial_charges(
        self,
        molecule: "Molecule",
        partial_charge_method: str,
        use_conformers: list["Quantity"] | None = None,
        strict_n_conformers: bool = False,
        normalize_partial_charges: bool = True,
        doi: str | None = None,
        file_hash: str | None = None,
        _cls: type["FrozenMolecule"] | None = None,
    ):
        """
        Compute partial charges with NAGL and store in ``self.partial_charges``

        Parameters
        ----------
        molecule
            Molecule for which partial charges are to be computed
        partial_charge_method
            The NAGL model to use. May be a path or the name of a model in a
            directory from the ``openforcefield.nagl_model_path`` entry point.
        use_conformers
            This argument is ignored as NAGL does not generate or consider
            coordinates during inference.
        strict_n_conformers
            This argument is ignored as NAGL does not generate or consider
            coordinates during inference.
        normalize_partial_charges : bool, default=True
            Whether to offset partial charges so that they sum to the total
            formal charge of the molecule. This is used to prevent accumulation
            of rounding errors when the partial charge generation method has
            low precision.
        doi
            Zenodo DOI to check if NAGL model file needs to be fetched. Passed
            directly to openff.nagl_models._dynamic_fetch.get_model, see docs
            on that method for more details.
        file_hash
            sha256 hash to check against NAGL model file. Passed
            directly to openff.nagl_models._dynamic_fetch.get_model, see docs
            on that method for more details.
        _cls : class
            Molecule constructor

        Raises
        ------
        ChargeMethodUnavailableError
            if the requested charge method can not be handled by this toolkit

        ChargeCalculationError
            if the charge method is supported by this toolkit, but fails
        """
        from openff.nagl_models._dynamic_fetch import get_model

        if partial_charge_method == "" or partial_charge_method == "None":
            raise FileNotFoundError(
                "NAGLToolkitWrapper.assign_partial_charges can not accept "
                "a blank model file name. There is no default model, one must be "
                "explicitly defined when being called."
            )

        if _cls is None:
            from openff.toolkit.topology.molecule import Molecule

            _cls = Molecule

        if use_conformers:
            warnings.warn(
                "`NAGLToolkitWrapper.assign_partial_charges` was passed optional argument "
                "`use_conformers` which will not be used. OpenFF NAGL does not generate "
                "conformers as part of assigning partial charges.",
                UserWarning,
                stacklevel=2,
            )

        if strict_n_conformers:
            warnings.warn(
                "`NAGLToolkitWrapper.assign_partial_charges` was passed optional argument "
                "`strict_n_conformers` which will not be used. OpenFF NAGL does not generate "
                "conformers as part of assigning partial charges.",
                UserWarning,
                stacklevel=2,
            )

        model_path = get_model(filename=partial_charge_method, doi=doi, file_hash=file_hash)

        import torch

        # no_grad: a model first used inside torch.inference_mode() can then still be used outside it
        with torch.no_grad():
            charges = self._load_model(model_path).compute_property(
                molecule,
                as_numpy=True,
                readout_name="am1bcc_charges",
                check_domains=True,
                error_if_unsupported=True,
            )

        molecule.partial_charges = Quantity(
            charges.astype(float),
            unit.elementary_charge,
        )

        if normalize_partial_charges:
            molecule._normalize_partial_charges()
