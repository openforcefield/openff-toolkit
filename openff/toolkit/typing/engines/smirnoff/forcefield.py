"""
Parameter assignment tools for the SMIRNOFF (SMIRKS Native Open Force Field) format.

.. codeauthor:: John D. Chodera <john.chodera@choderalab.org>
.. codeauthor:: David L. Mobley <dmobley@mobleylab.org>
.. codeauthor:: Peter K. Eastman <peastman@stanford.edu>

.. todo ::

   * Speed up overall import time by putting non-global imports only where they are needed

"""

import logging
import os
import pathlib
from importlib.metadata import entry_points
from typing import IO, TYPE_CHECKING, Any, Union

from packaging.version import Version

from openff.toolkit import Quantity
from openff.toolkit.typing.engines.smirnoff.io import ParameterIOHandler
from openff.toolkit.typing.engines.smirnoff.parameters import ParameterHandler
from openff.toolkit.typing.engines.smirnoff.plugins import load_handler_plugins
from openff.toolkit.utils.constants import (
    ALLOWED_AROMATICITY_MODELS,
    DEFAULT_AROMATICITY_MODEL,
)
from openff.toolkit.utils.exceptions import (
    ParameterHandlerRegistrationError,
    PartialChargeVirtualSitesError,
    SMIRNOFFAromaticityError,
    SMIRNOFFParseError,
    SMIRNOFFVersionError,
)
from openff.toolkit.utils.utils import (
    all_subclasses,
    convert_0_1_smirnoff_to_0_2,
    convert_0_2_smirnoff_to_0_3,
    convert_all_quantities_to_string,
    convert_all_strings_to_quantity,
    requires_package,
)

if TYPE_CHECKING:
    import openmm
    from openff.interchange import Interchange

    from openff.toolkit import Molecule
    from openff.toolkit.topology.topology import ImproperDict, Topology, ValenceDict
    from openff.toolkit.utils.base_wrapper import ToolkitWrapper
    from openff.toolkit.utils.toolkit_registry import ToolkitRegistry


__all__ = [
    "MAX_SUPPORTED_VERSION",
    "ForceField",
    "ParameterHandlerRegistrationError",
    "PartialChargeVirtualSitesError",
    "SMIRNOFFAromaticityError",
    "SMIRNOFFParseError",
    "SMIRNOFFVersionError",
    "get_available_force_fields",
]

logger = logging.getLogger(__name__)

# Directory paths used by ForceField to discover offxml files.
_installed_offxml_dir_paths: list[str] = []


def _get_installed_offxml_dir_paths() -> list[str]:
    """Return the list of directory paths where to search for offxml files.

    This function load the information by calling all the entry points
    registered in the "openff.forcefielddirs" group. Each entry point
    (i.e. a function) should return a list of paths to directories
    containing the offxml files.

    Returns
    -------
    installed_offxml_dir_paths :list[str]
        All the installed directory paths where ``ForceField`` will
        look for offxml files.

    """
    global _installed_offxml_dir_paths
    if len(_installed_offxml_dir_paths) == 0:
        # Find all registered entry points that should return a list of
        # paths to directories where to search for offxml files.
        for entry_point in entry_points().select(group="openforcefield.smirnoff_forcefield_directory"):
            _installed_offxml_dir_paths.extend(entry_point.load()())
    return _installed_offxml_dir_paths


def get_available_force_fields(full_paths=False):
    r"""
    Get the filenames of all available .offxml force field files.

    Availability is determined by what is discovered through the
    ``openforcefield.smirnoff_forcefield_directory`` entry point. If the
    ``openff-forcefields`` package is installed, this should include several
    .offxml files such as ``openff-1.0.0.offxml``.

    Parameters
    ----------
    full_paths
        If False, return the name of each available \*.offxml file.
        If True, return the full path to each available \*.offxml file.

    Returns
    -------
    available_force_fields
        List of available force field files

    """
    installed_paths = _get_installed_offxml_dir_paths()
    available_force_fields = []
    for installed_path in installed_paths:
        for globbed in pathlib.Path(installed_path).rglob("*.offxml"):
            if full_paths:
                available_force_fields.append(globbed.as_posix())
            else:
                available_force_fields.append(globbed.name)
    return available_force_fields


# TODO: Instead of having a global version number, alow each Force to have a separate version number
MAX_SUPPORTED_VERSION = "1.0"  # maximum version of the SMIRNOFF spec supported by this SMIRNOFF force field


class ForceField:
    """
    A factory that assigns SMIRNOFF parameters to a molecular system

    :class:`ForceField` is a factory that constructs an
    OpenMM :class:`System <openmm.openmm.System>` object from a
    :class:`Topology <openff.toolkit.topology.Topology>` object defining a
    (bio)molecular system containing one or more molecules.

    When a :class:`ForceField` object is created from one or more specified
    SMIRNOFF serialized representations, all :class:`ParameterHandler
    <openff.toolkit.typing.engines.smirnoff.parameters.ParameterHandler>`
    subclasses currently imported are identified and registered to handle
    different sections of the SMIRNOFF force field definition file(s).

    All :class:`ParameterIOHandler` subclasses currently imported are identified
    and registered to handle different serialization formats (such as XML).

    The force field definition is processed by these handlers to populate the
    ``ForceField`` object model data structures that can easily be manipulated
    via the API:

    Processing a :class:`Topology` object defining a chemical system will then
    call all :class:`ParameterHandler` objects in an order guaranteed to
    satisfy the declared processing order constraints of each
    :class:`ParameterHandler`.

    Examples
    --------

    Create a new ForceField object from the distributed OpenFF 2.0 ("Sage") file:

    >>> from openff.toolkit import ForceField
    >>> force_field = ForceField('openff-2.0.0.offxml')

    Create an OpenMM system from a :class:`openff.toolkit.topology.Topology` object:

    >>> from openff.toolkit import Molecule, Topology
    >>> ethanol = Molecule.from_smiles('CCO')
    >>> topology = Topology.from_molecules(molecules=[ethanol])
    >>> system = force_field.create_openmm_system(topology)

    Modify the long-range electrostatics method:

    >>> force_field.get_parameter_handler('Electrostatics').periodic_potential = 'PME'

    Inspect the first few vdW parameters:

    >>> low_precedence_parameters = force_field.get_parameter_handler('vdW').parameters[0:3]

    Retrieve the vdW parameters by SMIRKS string and manipulate it:

    >>> from openff.toolkit import unit
    >>> parameter = force_field.get_parameter_handler('vdW').parameters['[#1:1]-[#7]']
    >>> parameter.rmin_half += 0.1 * unit.angstroms
    >>> parameter.epsilon *= 1.02

    Make a child vdW type more specific (checking modified SMIRKS for validity):

    >>> force_field.get_parameter_handler('vdW').parameters[-1].smirks += '~[#53]'

    .. warning ::

       While we check whether the modified SMIRKS is still valid and has the appropriate valence type,
       we currently don't check whether the typing remains hierarchical, which could result in some types
       no longer being assignable because more general types now come *below* them and preferentially match.

    Delete a parameter:

    >>> del force_field.get_parameter_handler('vdW').parameters['[#1:1]-[#6X4]']

    Insert a parameter at a specific point in the parameter tree:

    >>> from openff.toolkit.typing.engines.smirnoff import vdWHandler
    >>> new_parameter = vdWHandler.vdWType(
    ...     smirks='[*:1]',
    ...     epsilon=0.0157*unit.kilocalories_per_mole,
    ...     rmin_half=0.6000*unit.angstroms,
    ... )
    >>> force_field.get_parameter_handler('vdW').parameters.insert(0, new_parameter)

    .. warning ::

       We currently don't check whether removing a parameter could accidentally remove the root type, so it's possible
       to no longer type all molecules this way.

    """

    def __init__(
        self,
        *sources,
        aromaticity_model: str = DEFAULT_AROMATICITY_MODEL,
        parameter_handler_classes: list[type[ParameterHandler]] | None = None,
        parameter_io_handler_classes: list[type[ParameterIOHandler]] | None = None,
        disable_version_check: bool = False,
        allow_cosmetic_attributes: bool = False,
        load_plugins: bool = False,
    ):
        """Create a new :class:`ForceField` object from one or more SMIRNOFF parameter definition sources.

        Parameters
        ----------
        sources
            One or more sources defining the SMIRNOFF force field to be loaded.
            Currently, only `the SMIRNOFF XML format <https://openforcefield.github.io/standards/standards/smirnoff/>`_
            is supported.  Each entry may be:

            * an absolute file path, a path relative to the current working directory, or a path relative to this
              module's data subdirectory (for built in force fields);
            * an open file-like object with a ``read()`` method from which the force field XML data can be loaded; or
            * a string containing the SMIRNOFF XML (OFFXML) content itself.  A string that does not resolve to a file
              is parsed directly as OFFXML.

            If multiple sources are specified, any top-level tags that are repeated will be merged if they are
            compatible, with sources appearing later in the sequence resulting in parameters that have higher
            precedence.  Support for multiple sources is primarily intended to allow solvent parameters to be specified
            by listing them last in the sequence.
        aromaticity_model
            The aromaticity model to use. Only OEAroModel_MDL is supported.
        parameter_handler_classes
            If not None, the specified set of ParameterHandler classes will be instantiated to create the parameter
            object model.  By default, all imported subclasses of ParameterHandler not loaded as plugins are
            automatically registered.
        parameter_io_handler_classes
            If not None, the specified set of ParameterIOHandler classes will be used to parse/generate serialized
            parameter sets.  By default, all imported subclasses of ParameterIOHandler are automatically registered.
        disable_version_check
            If True, will disable checks against the current highest supported force field version.
            This option is primarily intended for force field development.
        allow_cosmetic_attributes
            Whether to retain non-spec kwargs from data sources.
        load_plugins
            Whether to load ``ParameterHandler`` classes which have been registered
            by installed plugins.

        Examples
        --------

        Load one SMIRNOFF parameter set in XML format (searching the package data directory by default, which includes
        some standard parameter sets):

        >>> forcefield = ForceField('openff-2.0.0.offxml')

        Load multiple SMIRNOFF parameter sets:

        >>> from openff.toolkit._tests.utils import get_data_file_path
        >>> forcefield = ForceField('openff-2.0.0.offxml', get_data_file_path('test_forcefields/tip3p.offxml'))

        Load a parameter set from a string:

        >>> offxml = '<SMIRNOFF version="0.2" aromaticity_model="OEAroModel_MDL"/>'
        >>> forcefield = ForceField(offxml)

        See Also
        --------
        parse_sources

        Notes
        -----
        No effort is made to de-duplicate redundant parameters or parameters with identical SMIRKS patterns.

        """
        # Clear all object fields
        self._initialize()

        self.aromaticity_model = aromaticity_model
        # Store initialization options
        self.disable_version_check = disable_version_check
        # if True, we won't check which SMIRNOFF version number we're parsing

        # Register all ParameterHandler objects that will process SMIRNOFF force definitions
        # TODO: We need to change this to just find all ParameterHandler objects in this file;
        # otherwise, we can't define two different ParameterHandler subclasses to compare for a new type of energy term
        # since both will try to register themselves for the same XML tag and an Exception will be raised.
        if parameter_handler_classes is None:
            # TODO: What is the point of this argument? The default behavior includes a lot of logic.
            #       Unaware of cases in which the argument is used.

            internal_module = "openff.toolkit.typing.engines.smirnoff.parameters"

            # Plugins, if already loaded, are also subclasses of ParameterHandler and therefore
            # show up in all_subclasses, but we don't want them included here. Checking the
            # module each come from is the safest way to know which are plugins; another
            # option is explicitly defining a set of default handlers

            default_handlers: list[type[ParameterHandler]] = [
                handler for handler in all_subclasses(ParameterHandler) if handler.__module__ == internal_module
            ]

            # We could also track a list of the plugins that were already loaded, but that's not necessary here
            # since we're only cleaning out the handlers that were already registered.
            parameter_handler_classes = default_handlers

        if load_plugins:
            plugin_classes = load_handler_plugins()

            for plugin_class in plugin_classes:
                parameter_handler_classes.append(plugin_class)
                self._plugin_parameter_handler_classes.append(plugin_class)

        self._register_parameter_handler_classes(parameter_handler_classes)

        # Register all ParameterIOHandler objects that will process serialized parameter representations
        if parameter_io_handler_classes is None:
            parameter_io_handler_classes = all_subclasses(ParameterIOHandler)

        self._register_parameter_io_handler_classes(parameter_io_handler_classes)

        # Parse all sources containing SMIRNOFF parameter definitions
        self.parse_sources(sources, allow_cosmetic_attributes=allow_cosmetic_attributes)

    def _initialize(self):
        """
        Initialize all object fields.
        """
        self._MIN_SUPPORTED_SMIRNOFF_VERSION = Version("0.1")
        self._MAX_SUPPORTED_SMIRNOFF_VERSION = Version("0.3")
        # if True, will disable checking compatibility version
        self._disable_version_check = False
        self._aromaticity_model = DEFAULT_AROMATICITY_MODEL
        # Parameter handler classes that _can_ be initialized if needed
        self._parameter_handler_classes: dict[str, type[ParameterHandler]] = dict()
        # ParameterHandler classes to be instantiated for each parameter type
        self._parameter_handlers: dict[str, ParameterHandler] = dict()
        # classes of ParameterHandlers that were registered via the plugin interface
        self._plugin_parameter_handler_classes: list[type[ParameterHandler]] = list()
        # ParameterIOHandler classes that _can_ be initialiazed if needed
        self._parameter_io_handler_classes: dict[str, type[ParameterIOHandler]] = dict()
        # ParameterIO classes to be used for each file type
        self._parameter_io_handlers: dict[str, ParameterIOHandler] = dict()
        # It'd be much more convenient for these to only be str, and just default to the empty string
        self._author: str | None = None
        self._date: str | None = None

    def _check_smirnoff_version_compatibility(self, version: str):
        """
        Raise a parsing exception if the given file version is incompatible with this ForceField class.

        Parameters
        ----------
        version
            The SMIRNOFF version being read.

        Raises
        ------
        SMIRNOFFVersionError
            If an incompatible version is passed in.

        """
        from packaging.version import parse

        # Use PEP-440 compliant version number comparison, if requested
        if self.disable_version_check:
            pass
        else:
            if (parse(str(version)) > parse(str(self._MAX_SUPPORTED_SMIRNOFF_VERSION))) or (
                parse(str(version)) < parse(str(self._MIN_SUPPORTED_SMIRNOFF_VERSION))
            ):
                raise SMIRNOFFVersionError(
                    f"SMIRNOFF offxml file was written with version {version}, but this version of "
                    f"ForceField only supports version {self._MIN_SUPPORTED_SMIRNOFF_VERSION} to "
                    f"version {self._MAX_SUPPORTED_SMIRNOFF_VERSION}"
                )

    @property
    def aromaticity_model(self) -> str:
        """Returns the aromaticity model for this ForceField object.

        Returns
        -------
        aromaticity_model
            The aromaticity model for this force field.
        """
        return self._aromaticity_model

    @aromaticity_model.setter
    def aromaticity_model(self, aromaticity_model: str):
        """
        Register that this force field is using an aromaticity model. Will check for
        compatibility with other aromaticity model(s) already in use.

        Parameters
        ----------
        aromaticity_model
            The aromaticity model to register.

        Raises
        ------
        SMIRNOFFAromaticityError
            If an incompatible aromaticity model is passed in.

        Notes
        -----
           * Currently, the only supported aromaticity model is 'OEAroModel_MDL'.

        """
        # Implement better logic here if we ever support another aromaticity model
        if aromaticity_model not in ALLOWED_AROMATICITY_MODELS:
            raise SMIRNOFFAromaticityError(
                f"Read aromaticity model {aromaticity_model} which is not in the set of allowed aromaticity models: "
                f"{ALLOWED_AROMATICITY_MODELS}"
            )

        self._aromaticity_model = aromaticity_model

    def _add_author(self, author: str):
        """
        Add an author to this force field. If this functional is called multiple times, all provided authors
        will be concatenated with the string " AND ". No redundancy checking is performed by this function.

        Parameters
        ----------
        author
            The author to add to this ForceField object
        """
        if self._author is None:
            self._author = author
        else:
            self._author += " AND " + author

    def _add_date(self, date: str):
        """
        Add an date to this force field. If this functional is called multiple times, all provided dates
        will be concatenated with the string " AND ". No redundancy checking is performed by this function.

        Parameters
        ----------
        date
            The author to add to this ForceField object
        """
        if self._date is None:
            self._date = date
        else:
            self._date += " AND " + date

    @property
    def author(self) -> str | None:
        """Returns the author data for this ForceField object. If not defined in any loaded files, this will be None.

        Returns
        -------
        author
            The author data for this force field.
        """
        return self._author

    @author.setter
    def author(self, author: str | None):
        """Set the author data for this ForceField object. If not defined in any loaded files, this will be None.

        Parameters
        ----------
        author
            The author data to set for this force field.
        """
        self._author = author

    @property
    def date(self) -> str | None:
        """Returns the date data for this ForceField object. If not defined in any loaded files, this will be None.

        Returns
        -------
        date
            The date data for this force field.
        """
        return self._date

    @date.setter
    def date(self, date: str | None):
        """Set the author data for this ForceField object. If not defined in any loaded files, this will be None.

        Parameters
        ----------
        date
            The date data to set for this force field.
        """
        self._date = date

    def _register_parameter_handler_classes(
        self,
        parameter_handler_classes: list[type[ParameterHandler]],
    ):
        """
        Register multiple ParameterHandler classes, ensuring they specify unique tags to process

        Parameters
        ----------
        parameter_handler_classes
           List of ParameterHandler classes to register for this ForceField.
        """
        for parameter_handler_class in parameter_handler_classes:
            tagname = parameter_handler_class._TAGNAME
            if tagname is not None:
                if tagname in self._parameter_handler_classes:
                    raise ParameterHandlerRegistrationError(
                        f"Attempting to register ParameterHandler {parameter_handler_class}, which provides a parser "
                        "for tag '{tagname}', but ParameterHandler {self._parameter_handler_classes[tagname]} has "
                        "already been registered to handle that tag."
                    )
                self._parameter_handler_classes[tagname] = parameter_handler_class

    def _register_parameter_io_handler_classes(
        self,
        parameter_io_handler_classes: list[type[ParameterIOHandler]],
    ):
        """
        Register multiple ParameterIOHandler classes, ensuring they specify unique suffixes

        Parameters
        ----------
        parameter_io_handler_classes
            All specified ParameterIOHandler classes will be registered as ways to translate to/from the object model
            to serialized parameter sets.

        Raises
        ------
        Exception
            If two ParameterIOHandlers are attempted to be registered for the same file format.

        """
        for parameter_io_handler_class in parameter_io_handler_classes:
            serialization_format = parameter_io_handler_class._FORMAT
            if serialization_format is not None:
                if serialization_format in self._parameter_io_handler_classes.keys():
                    raise ParameterHandlerRegistrationError(
                        f"Attempting to register ParameterIOHandler {parameter_io_handler_class}, which provides a IO "
                        "parser for format '{serialization_format}', but ParameterIOHandler "
                        "{self._parameter_io_handler_classes[serialization_format]} has already been registered to "
                        "handle that tag."
                    )
                self._parameter_io_handler_classes[serialization_format] = parameter_io_handler_class

    def register_parameter_handler(self, parameter_handler: ParameterHandler):
        """
        Register a new ParameterHandler for a specific tag, making it
        available for lookup in the ForceField.

        Parameters
        ----------
        parameter_handler
            The ParameterHandler to register. The TAGNAME attribute of this object will be used as the key for
            registration.

        """
        if not parameter_handler._TAGNAME:
            raise ValueError("Handler's `_TAGNAME` must not be `None`.")

        tagname = parameter_handler._TAGNAME
        if tagname in self._parameter_handlers.keys():
            raise ParameterHandlerRegistrationError(
                f"Tried to register parameter handler '{parameter_handler}' for tag '{tagname}', but "
                f"tag is already registered to {self._parameter_handlers[tagname]}"
            )

        self._parameter_handlers[parameter_handler._TAGNAME] = parameter_handler
        self._parameter_handler_classes[parameter_handler._TAGNAME] = type(parameter_handler)

    def register_parameter_io_handler(self, parameter_io_handler: ParameterIOHandler):
        """
        Register a new ParameterIOHandler, making it available for lookup in the ForceField.

        Parameters
        ----------
        parameter_io_handler
            The ParameterIOHandler to register. The FORMAT attribute of this object will be used
            to associate it to a file format/suffix.

        """
        io_format = parameter_io_handler._FORMAT
        if io_format in self._parameter_io_handlers.keys():
            raise ParameterHandlerRegistrationError(
                f"Tried to register parameter IO handler '{parameter_io_handler}' for tag '{io_format}', but "
                f"tag is already registered to {self._parameter_io_handlers[io_format]}"
            )
        self._parameter_io_handlers[io_format] = parameter_io_handler

    @property
    def registered_parameter_handlers(self) -> list[str]:
        """
        Return the list of registered parameter handlers by name

        Returns
        -------
            registered_parameter_handlers

        """
        return [*self._parameter_handlers.keys()]

    def get_parameter_handler(
        self,
        tagname: str,
        handler_kwargs: dict | None = None,
        allow_cosmetic_attributes: bool = False,
    ) -> ParameterHandler:
        """Retrieve the parameter handlers associated with the provided tagname.

        If the parameter handler has not yet been instantiated, it will be created and returned.
        If a parameter handler object already exists, it will be checked for compatibility
        and an Exception raised if it is incompatible with the provided kwargs. If compatible, the
        existing ParameterHandler will be returned.

        Parameters
        ----------
        tagname
            The name of the parameter to be handled.
        handler_kwargs
            Dict to be passed to the handler for construction or checking compatibility. If this is None and no
            existing ParameterHandler exists for the desired tag, a handler will be initialized with all default
            values. If this is None and a handler for the desired tag exists, the existing ParameterHandler will
            be returned.
        allow_cosmetic_attributes
            Whether to permit non-spec kwargs in smirnoff_data.

        Returns
        -------
        handler

        Raises
        ------
        KeyError
            If there is no ParameterHandler for the given tagname
        """
        # If there are no kwargs for the handler, initialize handler_kwargs as an empty dict
        skip_version_check = False
        if handler_kwargs is None:
            handler_kwargs = dict()
            skip_version_check = True

        # Ensure that the ForceField has a ParameterHandler class registered that can handle this tag
        ph_class = self._get_parameter_handler_class(tagname)

        if tagname in self._parameter_handlers:
            # If a handler of this class already exists, ensure that the two handlers encode compatible science
            old_handler = self._parameter_handlers[tagname]
            # If no handler kwargs were provided, skip the compatibility check
            if handler_kwargs != {}:
                # Initialize a new instance of this parameter handler class with the given kwargs
                new_handler = ph_class(
                    **handler_kwargs,
                    allow_cosmetic_attributes=allow_cosmetic_attributes,
                    skip_version_check=skip_version_check,
                )
                old_handler.check_handler_compatibility(new_handler)
            return_handler = old_handler
        elif tagname in self._parameter_handler_classes:
            # Otherwise, register this handler in the force field
            # Initialize a new instance of this parameter handler class with the given kwargs
            new_handler = ph_class(
                **handler_kwargs,
                allow_cosmetic_attributes=allow_cosmetic_attributes,
                skip_version_check=skip_version_check,
            )
            self.register_parameter_handler(new_handler)
            return_handler = new_handler

        return return_handler

    def get_parameter_io_handler(self, io_format: str) -> ParameterIOHandler:
        """Retrieve the parameter handlers associated with the provided tagname.
        If the parameter IO handler has not yet been instantiated, it will be created.

        Parameters
        ----------
        io_format
            The name of the io format to be handled.

        Returns
        -------
        io_handler

        Raises
        ------
        KeyError
            If there is no ParameterIOHandler for the given tagname
        """
        # Uppercase the format string to avoid case mismatches
        io_format = io_format.upper()

        # Remove "." (ParameterIOHandler tags do not include it)
        io_format = io_format.strip(".")

        # Find or initialize ParameterIOHandler for this format
        if io_format in self._parameter_io_handlers.keys():
            return self._parameter_io_handlers[io_format]
        elif io_format in self._parameter_io_handler_classes.keys():
            new_handler_class = self._parameter_io_handler_classes[io_format]
            io_handler = new_handler_class()
            self.register_parameter_io_handler(io_handler)
            return io_handler
        else:
            raise KeyError(
                f"Cannot find a registered parameter IO handler for format '{io_format}'\n"
                f"Registered parameter IO handlers: {self._parameter_io_handlers.keys()}\n"
            )

    def deregister_parameter_handler(
        self,
        handler: str | ParameterHandler,
    ):
        """
        Deregister a parameter handler specified by tag name, class, or instance.

        Parameters
        ----------
        handler
            The handler to deregister.
        """
        if isinstance(handler, ParameterHandler):
            tagname = handler.TAGNAME
        elif isinstance(handler, str):  # Catch case of name (as str) before checking subclass
            tagname = handler
        elif issubclass(handler, ParameterHandler):
            tagname = handler._TAGNAME
        else:
            tagname = handler
        del self._parameter_handlers[tagname]

    def parse_sources(self, sources, allow_cosmetic_attributes: bool = True):
        """Parse a SMIRNOFF force field definition.

        Parameters
        ----------
        sources
            An iterable of sources defining the SMIRNOFF force field to be loaded.  A bare string is iterated
            character by character, so a single string source must be wrapped in a list.  Currently, only
            `the SMIRNOFF XML format <https://openforcefield.github.io/standards/standards/smirnoff/>`_ is supported.
            Each entry may be a file path (absolute, relative to the current working directory, or relative to this
            module's data subdirectory for built in force fields), an open file-like object with a ``read()`` method,
            or a string containing the SMIRNOFF XML (OFFXML) content itself; see :meth:`parse_smirnoff_from_source`.
            If multiple sources are specified, any top-level tags that are repeated will be merged if they are
            compatible, with sources appearing later in the sequence resulting in parameters that have higher
            precedence.  Support for multiple sources is primarily intended to allow solvent parameters to be
            specified by listing them last in the sequence.
        allow_cosmetic_attributes
            Whether to permit non-spec kwargs present in the source.

        Notes
        -----

            * New SMIRNOFF sections are handled independently, as if they were specified in the same file.
            * If a SMIRNOFF section that has already been read appears again, its definitions are appended to the end
                of the previously-read definitions if the sections are configured with compatible attributes;
                otherwise, an ``IncompatibleTagException`` is raised.

        """
        # Ensure that we are working with an iterable
        try:
            sources = iter(sources)
        except TypeError:
            # Make iterable object
            sources = [sources]

        # TODO: If a non-first source fails here, the force field might be partially modified
        for source in sources:
            smirnoff_data = self.parse_smirnoff_from_source(source)
            self._load_smirnoff_data(smirnoff_data, allow_cosmetic_attributes=allow_cosmetic_attributes)

    def _to_smirnoff_data(self, discard_cosmetic_attributes: bool = False) -> dict:
        """
        Convert this ForceField and all related ParameterHandlers to a dict representing a SMIRNOFF
        data object.

        Parameters
        ----------
        discard_cosmetic_attributes
            Whether to discard any non-spec attributes stored in the ForceField.

        Returns
        -------
        smirnoff_data
            A nested dict representing this ForceField as a SMIRNOFF data object.

        """
        l1_dict: dict[str, str | dict] = dict()

        # Assume we will write out SMIRNOFF data in compliance with the max supported spec version
        l1_dict["version"] = str(self._MAX_SUPPORTED_SMIRNOFF_VERSION)

        # Write out the aromaticity model used
        l1_dict["aromaticity_model"] = self._aromaticity_model

        # Write out author and date (if they have been set)
        if self._author is not None:
            l1_dict["Author"] = self._author

        # Write out author and date (if they have been set)
        if self._date is not None:
            l1_dict["Date"] = self._date

        for parameter_handler in self._parameter_handlers.values():
            # If _TAGNAME is None, the default value, an error should have been
            # thrown upon registering it, so assume it is str here
            handler_tag: str = parameter_handler._TAGNAME  # type: ignore[assignment]
            l1_dict[handler_tag] = parameter_handler.to_dict(discard_cosmetic_attributes=discard_cosmetic_attributes)

        smirnoff_data: dict[str, dict] = dict()
        smirnoff_data["SMIRNOFF"] = l1_dict

        return convert_all_quantities_to_string(smirnoff_data)

    # TODO: Should we call this "from_dict"?
    def _load_smirnoff_data(
        self,
        smirnoff_data: dict,
        allow_cosmetic_attributes: bool = False,
    ):
        """
        Add parameters from a SMIRNOFF-format data structure to this ForceField.

        Parameters
        ----------
        smirnoff_data
            A representation of a SMIRNOFF-format data structure. Begins at top-level 'SMIRNOFF' key.
        allow_cosmetic_attributes
            Whether to permit non-spec kwargs in smirnoff_data.
        """
        import packaging.version

        # Check that the SMIRNOFF version of this data structure is supported by this ForceField implementation

        if "SMIRNOFF" in smirnoff_data:
            version = smirnoff_data["SMIRNOFF"]["version"]
        elif "SMIRFF" in smirnoff_data:
            version = smirnoff_data["SMIRFF"]["version"]
        else:
            raise SMIRNOFFParseError("'version' attribute must be specified in SMIRNOFF tag")

        self._check_smirnoff_version_compatibility(str(version))

        # Convert 0.1 spec files to 0.3 SMIRNOFF data format by converting
        # from 0.1 spec to 0.2, then 0.2 to 0.3
        if packaging.version.parse(str(version)) == packaging.version.parse("0.1"):
            # NOTE: This will convert the top-level "SMIRFF" tag to "SMIRNOFF"
            smirnoff_data = convert_0_1_smirnoff_to_0_2(smirnoff_data)
            smirnoff_data = convert_0_2_smirnoff_to_0_3(smirnoff_data)

        # Convert 0.2 spec files to 0.3 SMIRNOFF data format by removing units
        # from section headers and adding them to quantity strings at all levels.
        elif packaging.version.parse(str(version)) == packaging.version.parse("0.2"):
            smirnoff_data = convert_0_2_smirnoff_to_0_3(smirnoff_data)

        # Ensure that SMIRNOFF is a top-level key of the dict
        if "SMIRNOFF" not in smirnoff_data:
            raise SMIRNOFFParseError("'SMIRNOFF' must be a top-level key in the SMIRNOFF object model")

        # Check that the aromaticity model required by this parameter set is compatible with
        # others loaded by this ForceField
        if "aromaticity_model" in smirnoff_data["SMIRNOFF"]:
            aromaticity_model = smirnoff_data["SMIRNOFF"]["aromaticity_model"]
            self.aromaticity_model = aromaticity_model

        elif self._aromaticity_model is None:
            raise SMIRNOFFParseError(
                "'aromaticity_model' attribute must be specified in SMIRNOFF "
                "tag, or contained in a previously-loaded SMIRNOFF data source"
            )

        if "Author" in smirnoff_data["SMIRNOFF"]:
            self._add_author(smirnoff_data["SMIRNOFF"]["Author"])

        if "Date" in smirnoff_data["SMIRNOFF"]:
            self._add_date(smirnoff_data["SMIRNOFF"]["Date"])

        # Go through the whole SMIRNOFF data structure, trying to convert all strings to Quantity
        smirnoff_data = convert_all_strings_to_quantity(
            smirnoff_data,
            ignore_keys=["smirks", "name", "id", "parent_id"],
        )

        # Go through the subsections, delegating each to the proper ParameterHandler

        # Define keys which are expected from the spec, but are not parameter sections
        l1_spec_keys = ["Author", "Date", "version", "aromaticity_model"]
        # TODO: Throw SMIRNOFFSpecError for unrecognized keywords

        for parameter_name in smirnoff_data["SMIRNOFF"]:
            # Skip (for now) cosmetic l1 items. They're handled above
            if parameter_name in l1_spec_keys:
                continue
            # Handle cases where a parameter name has no info (eg. ToolkitAM1BCC)
            if smirnoff_data["SMIRNOFF"][parameter_name] is None:
                # "get"ting the parameter handler here will also initialize it.
                _ = self.get_parameter_handler(parameter_name, {})
                continue

            # Otherwise, we expect this l1_key to correspond to a ParameterHandler
            section_dict = smirnoff_data["SMIRNOFF"][parameter_name]

            # TODO: Implement a ParameterHandler.from_dict() that knows how to deserialize itself for extensibility.
            #       We could let it load the ParameterTypes from the dict and append them to the existing handler
            #       after verifying that they are compatible.

            # Get the parameter types serialization that is not passed to the ParameterHandler constructor.
            ph_class = self._get_parameter_handler_class(parameter_name)
            try:
                infotype = ph_class._INFOTYPE
                parameter_list_tagname = infotype._ELEMENT_NAME  # type: ignore[union-attr]
            except AttributeError:
                # The ParameterHandler doesn't have ParameterTypes (e.g. ToolkitAM1BCCHandler).
                parameter_list_dict = {}
            else:
                parameter_list_dict = section_dict.pop(parameter_list_tagname, {})

            # Must be wrapped into its own tag.
            # Assumes that parameter_list_dict is always a list

            # If the parameter list isn't empty, it must be transferred into its own tag.
            # This is necessary for deserializing SMIRNOFF force field sections which may or may
            # not have any smirks-based elements (like an empty ChargeIncrementModel section)
            if parameter_list_dict != {}:
                parameter_list_dict = {parameter_list_tagname: parameter_list_dict}

            # Retrieve or create parameter handler, passing in section_dict to check for
            # compatibility if a handler for this parameter name already exists
            handler = self.get_parameter_handler(
                parameter_name,
                section_dict,
                allow_cosmetic_attributes=allow_cosmetic_attributes,
            )
            handler._add_parameters(parameter_list_dict, allow_cosmetic_attributes=allow_cosmetic_attributes)

    def parse_smirnoff_from_source(self, source: str | IO) -> dict:
        """
        Reads a SMIRNOFF data structure from a source, which can be one of many types.

        Parameters
        ----------
        source
            Source defining the SMIRNOFF force field to be loaded.  Currently, only `the SMIRNOFF XML format
            <https://openforcefield.github.io/standards/standards/smirnoff/>`_ is supported.  The source may be an
            absolute file path, a path relative to the current working directory, a path relative to this module's data
            subdirectory (for built in force fields), an open file-like object with a ``read()`` method from which
            the force field XML data can be loaded, or a string containing the SMIRNOFF XML (OFFXML) content itself.
            A string is first looked up as a file name; if no such file exists it is parsed directly as OFFXML.

        Returns
        -------
        smirnoff_data
            A representation of a SMIRNOFF-format data structure. Begins at top-level 'SMIRNOFF' key.

        """
        # First, see if a file exists with a name `source` in the current directory or in directories known to the
        # plugin system. It could also be a raw XML-like string ...
        if isinstance(source, str):
            # Try first the simple path.
            searched_dirs_paths: list[str] = [os.getcwd()]
            # Then try a relative file path w.r.t. an installed directory.
            searched_dirs_paths.extend(_get_installed_offxml_dir_paths())

            # Determine the actual path of the file.
            # TODO: What is desired toolkit behavior if two files with the desired name are available?
            for dir_path in searched_dirs_paths:
                for file_path in pathlib.Path(dir_path).glob("*.offxml"):
                    if str(file_path.name).lower() == source.lower():
                        source = str(file_path.absolute())
                        break

        else:
            # ... or a file-like object, in which case we shouldn't look through the plugin system.
            # if it's raw bytes, no need to search for paths, either.
            searched_dirs_paths = list()

        # Process all SMIRNOFF definition files or objects
        # QUESTION: Allow users to specify force field URLs so they can pull force field definitions from the web too?
        io_formats_to_try = self._parameter_io_handler_classes.keys()

        # Parse content depending on type
        for parameter_io_format in io_formats_to_try:
            parameter_io_handler = self.get_parameter_io_handler(parameter_io_format)

            # Try parsing as a force field file or file-like object
            try:
                smirnoff_data = parameter_io_handler.parse_file(source)
                return smirnoff_data
            except SMIRNOFFParseError as e:
                exception_type = type(e)
                exception_context = "while trying to parse source as an object"
                exception_msg = e.msg
            except OSError:
                # If this is not a file path or a file handle, attempt parsing as a string.
                # TODO: Do we actually support parsing bytes?
                try:
                    smirnoff_data = parameter_io_handler.parse_string(source)
                    return smirnoff_data
                except SMIRNOFFParseError as e:
                    exception_type = type(e)
                    exception_context = "while trying to parse source as a file"
                    exception_msg = e.args[0]

        # If we haven't returned by now, the parsing was unsuccessful
        # There is different parsing behavior for str and file-like objects, so raise errors separately
        if isinstance(source, str):
            pretty_searched_paths = "\n    ".join(searched_dirs_paths)
            msg = (
                f"Source '{source}' could not be read. If this is a file, ensure that the path is correct.\n"
                f"Looked in the following paths and found no files named '{source}':"
                f"\n    {pretty_searched_paths}\n"
                f"If '{source}' is present as a file, ensure it is in a known SMIRNOFF encoding.\n"
                f"Valid formats are: {[*self._parameter_io_handler_classes.keys()]}\n"
                f"Parsing failed {exception_context} with the following exception and "
                f"message:\n{exception_type}\n{exception_msg}\n"
            )

        else:
            msg = (
                f"Source '{source}' could not be read.\n"
                f"Parsing failed {exception_context} with the following exception and message:\n"
                f"{exception_type}\n{exception_msg}\n"
            )

        raise OSError(msg)

    def to_string(
        self,
        io_format: str | ParameterIOHandler = "XML",
        discard_cosmetic_attributes: bool = False,
    ) -> str:
        """
        Write this Forcefield and all its associated parameters to a string in a given format which
        complies with the SMIRNOFF spec.


        Parameters
        ----------
        io_format
            The serialization format to write to
        discard_cosmetic_attributes
            Whether to discard any non-spec attributes stored in the ForceField.

        Returns
        -------
        forcefield_string
            The string representation of the serialized force field
        """
        # Resolve which IO handler to use
        if isinstance(io_format, ParameterIOHandler):
            io_handler = io_format
        else:
            io_handler = self.get_parameter_io_handler(io_format)

        smirnoff_data = self._to_smirnoff_data(discard_cosmetic_attributes=discard_cosmetic_attributes)
        string_data = io_handler.to_string(smirnoff_data)
        return string_data

    def to_file(
        self,
        filename: str,
        io_format: str | ParameterIOHandler | None = None,
        discard_cosmetic_attributes: bool = False,
    ) -> None:
        """
        Write this Forcefield and all its associated parameters to a string in a given format which
        complies with the SMIRNOFF spec.

        Parameters
        ----------
        filename
            The filename to write to
        io_format
            The serialization format to write out. If None, will attempt to be inferred from the filename.
        discard_cosmetic_attributes
            Whether to discard any non-spec attributes stored in the ForceField.

        """
        if io_format is None:
            _, io_format = os.path.splitext(filename)

        # Resolve which IO handler to use
        if isinstance(io_format, ParameterIOHandler):
            io_handler = io_format
        else:
            # Handle the fact that .offxml is the same as .xml
            if io_format.lower() == "offxml" or io_format.lower() == ".offxml":
                io_format = "xml"
            io_handler = self.get_parameter_io_handler(io_format)

        # Write out the SMIRNOFF data to the IOHandler
        smirnoff_data = self._to_smirnoff_data(discard_cosmetic_attributes=discard_cosmetic_attributes)
        io_handler.to_file(filename, smirnoff_data)

    def combine(
        self,
        other: "ForceField",
    ) -> "ForceField":
        """
        Combine this `ForceField` with another `ForceField`, returning a new `ForceField`.

        The same rules as `ForceField.__init__` are followed.
        """
        import copy

        combined = copy.deepcopy(self)

        combined._load_smirnoff_data(
            smirnoff_data=other._to_smirnoff_data(
                discard_cosmetic_attributes=False,
            ),
            allow_cosmetic_attributes=True,
        )

        return combined

    # TODO: Should we also accept a Molecule as an alternative to a Topology?
    @requires_package("openmm")
    def create_openmm_system(
        self,
        topology: "Topology",
        *,
        toolkit_registry: Union["ToolkitRegistry", "ToolkitWrapper"] | None = None,
        charge_from_molecules: list["Molecule"] | None = None,
        partial_bond_orders_from_molecules: list["Molecule"] | None = None,
        allow_nonintegral_charges: bool = False,
    ) -> "openmm.System":
        """Create an OpenMM System from this ForceField and a Topology.

        Note that most force fields specify their own partial charges, and any
        partial charges defined on the ``Molecule`` objects in the topology are
        ignored. To use custom partial charges, see the
        ``charge_from_molecules`` argument.

        Parameters
        ----------
        topology
            The ``Topology`` which is to be parameterized with this
            ``ForceField``.
        toolkit_registry
            The toolkit registry to use for parametrization (eg, for calculating
            partial charges and partial bond orders)
        charge_from_molecules
            Take partial charges from the input topology rather than calculating
            them. This may be useful for avoiding recalculating charges, but
            take care to ensure that your charges are appropriate for the force
            field.
        partial_bond_orders_from_molecules
            Take partial bond orders from the input topology rather than
            calculating them. This may be useful for avoiding recalculating
            PBOs, but take to ensure that they are appropriate for the
            force field.
        allow_nonintegral_charges
            Allow charges that do not sum to an integer.
        """
        return self.create_interchange(
            topology,
            toolkit_registry,
            charge_from_molecules=charge_from_molecules,
            partial_bond_orders_from_molecules=partial_bond_orders_from_molecules,
            allow_nonintegral_charges=allow_nonintegral_charges,
        ).to_openmm(combine_nonbonded_forces=True)

    @requires_package("openff.interchange")
    def create_interchange(
        self,
        topology: "Topology",
        toolkit_registry: Union["ToolkitRegistry", "ToolkitWrapper"] | None = None,
        charge_from_molecules: list["Molecule"] | None = None,
        partial_bond_orders_from_molecules: list["Molecule"] | None = None,
        allow_nonintegral_charges: bool = False,
    ) -> "Interchange":
        """
        Create an Interchange object from a ForceField, Topology, and (optionally) box vectors.

        Parameters
        ----------
        topology
            The topology to create this `Interchange` object from.
        toolkit_registry
            The toolkit registry to use for parametrization (eg, for calculating
            partial charges and partial bond orders)
        charge_from_molecules
            Take charges from the input topology rather than calculating them.
            This may be useful for avoiding recalculating charges, but take care
            to ensure that your charges are appropriate for the force field.
        partial_bond_orders_from_molecules
            Take partial bond orders from the input topology rather than
            calculating them. This may be useful for avoiding recalculating
            PBOs, but take to ensure that they are appropriate for the
            force field.
        allow_nonintegral_charges
            Allow charges that do not sum to an integer.

        Returns
        -------
        interchange
            An `Interchange` object resulting from applying this `ForceField` to a `Topology`.

        """
        from openff.interchange import Interchange

        from openff.toolkit.utils.toolkit_registry import toolkit_registry_manager

        if toolkit_registry is not None:
            used_registry = toolkit_registry
        else:
            from openff.toolkit.utils.toolkits import GLOBAL_TOOLKIT_REGISTRY

            used_registry = GLOBAL_TOOLKIT_REGISTRY

        with toolkit_registry_manager(used_registry):
            return Interchange.from_smirnoff(
                force_field=self,
                topology=topology,
                charge_from_molecules=charge_from_molecules,
                partial_bond_orders_from_molecules=partial_bond_orders_from_molecules,
                allow_nonintegral_charges=allow_nonintegral_charges,
            )

    def label_molecules(self, topology: "Topology") -> list[dict[str, Union[dict, "ValenceDict", "ImproperDict"]]]:
        """
        Return a list of labels storing parameters applied from each handler to each molecule in the topology.

        For each molecule, there is a dictionary of mapping handler names (keys) to valence dicts (values,
        type `ValenceDict`, `ImproperDict`, or `dict` depending on the handler). Each valence dict maps
        tuples of atom indices (keys) to applied parameter types (values).

        .. todo::
           What is the most useful API for this method?

           - Should we instead accept :class:`Molecule` objects as input and
             individually return labels?

        Parameters
        ----------
        topology
            A `Topology` object containing molecule(s) to be labeled

        Returns
        -------
        molecule_labels
            List of labels for molecules. Each entry in the list corresponds to one molecule in the
            `Topology` and is a dictionary mapping a handler name to a valence dict. Each valence
            dict maps tuples of atom indices to applied parameter types.
        """
        from openff.toolkit.typing.engines.smirnoff.parameters import VirtualSiteHandler

        # Label each chemically unique molecule once and remap matches to identical copies.
        molecule_labels: list[dict[str, dict | ValenceDict | ImproperDict]] = [
            {} for _ in range(topology.n_molecules)
        ]

        for unique_mol_idx, group in topology.identical_molecule_groups.items():
            unique_mol_topology = topology.molecule(unique_mol_idx).to_topology()
            unique_molecule_labels: dict[str, dict | ValenceDict | ImproperDict] = {}

            for tag, parameter_handler in self._parameter_handlers.items():
                param_is_list = type(parameter_handler) is VirtualSiteHandler

                matches = parameter_handler.find_matches(unique_mol_topology)

                # Remove the chemical environment matches from the
                # matched results.

                # Because we sometimes need to enforce atom ordering,
                # `matches` here is not a normal `dict`, but rather
                # one that transforms keys in arbitrary ways. Thus,
                # we need to make a copy of its specific class here.

                parameter_matches = matches.__class__()

                # Now make parameter_matches into a dict mapping
                # match objects to ParameterTypes

                if param_is_list:
                    for match in matches:
                        parameter_matches[match] = [m.parameter_type for m in matches[match]]
                else:
                    for match in matches:
                        parameter_matches[match] = matches[match].parameter_type

                unique_molecule_labels[tag] = parameter_matches

            molecule_labels[unique_mol_idx] = unique_molecule_labels

            for mol_instance_idx, atom_map in group:
                if mol_instance_idx == unique_mol_idx:
                    continue

                is_identity_map = all(k == v for k, v in atom_map.items())
                instance_labels: dict[str, dict | ValenceDict | ImproperDict] = {}

                for tag, unique_parameter_matches in unique_molecule_labels.items():
                    param_is_list = type(self._parameter_handlers[tag]) is VirtualSiteHandler
                    parameter_matches = unique_parameter_matches.__class__()

                    if is_identity_map:
                        if param_is_list:
                            for match, params in unique_parameter_matches.items():
                                parameter_matches[match] = list(params)
                        else:
                            parameter_matches.update(unique_parameter_matches)
                    else:
                        if param_is_list:
                            for match, params in unique_parameter_matches.items():
                                remapped_match = tuple(atom_map[idx] for idx in match)
                                parameter_matches[remapped_match] = list(params)
                        else:
                            for match, param in unique_parameter_matches.items():
                                remapped_match = tuple(atom_map[idx] for idx in match)
                                parameter_matches[remapped_match] = param

                    instance_labels[tag] = parameter_matches

                molecule_labels[mol_instance_idx] = instance_labels

        return molecule_labels

    def _get_parameter_handler_class(self, tagname: str) -> type[ParameterHandler]:
        """Retrieve the ParameterHandler class associated to the tagname and throw a custom error if not found."""
        try:
            ph_class = self._parameter_handler_classes[tagname]
        except KeyError:
            msg = f"Cannot find a registered parameter handler class for tag '{tagname}'\n"
            msg += f"Known parameter handler class tags are {self._parameter_handler_classes.keys()}"
            raise KeyError(msg)
        return ph_class

    @requires_package("openff.interchange")
    def get_partial_charges(self, molecule: "Molecule", **kwargs: Any) -> Quantity:
        """Generate the partial charges for the given molecule in this force field.

        Parameters
        ----------
        molecule
            The ``Molecule`` corresponding to the system to be parameterized
        toolkit_registry
            The toolkit registry to use for operations like conformer generation and
            partial charge assignment.

        Returns
        -------
        charges
            The partial charges of the provided molecule in this force field.

        Raises
        ------
        PartialChargeVirtualSitesError
            If the ``ForceField`` applies virtual sites to the ``Molecule``.
            ``get_partial_charges`` cannot identify which virtual site charges
            may belong to which atoms in this case.

        Other exceptions
            As any ``ParameterHandler`` may in principle modify charges, the entire
            force field must be applied to the molecule to produce the charges.
            Calls to this method from incorrectly or incompletely specified ``ForceField``
            objects thus may raise an exception.

        Examples
        --------

        >>> from openff.toolkit import ForceField, Molecule
        >>> ethanol = Molecule.from_smiles('CCO')
        >>> force_field = ForceField('openff-2.0.0.offxml')

        Assign partial charges to the molecule according to the force field:

        >>> ethanol.partial_charges = force_field.get_partial_charges(ethanol)

        Use the assigned partial charges when creating an OpenMM ``System``:

        >>> topology = ethanol.to_topology()
        >>> system = force_field.create_openmm_system(
        ...    topology,
        ...    charge_from_molecules=[ethanol]
        ... )

        This is especially useful when you want to create multiple systems
        with the same molecule or molecules, as it allows the expensive
        charge calculation to be cached.

        """
        from openff.toolkit import Molecule, unit

        if not isinstance(molecule, Molecule):
            raise ValueError(
                f"`molecule` argument must be a `Molecule` or subclass object. Found type {type(molecule)}"
            )

        return Quantity(
            [
                c.m
                for c in self.create_interchange(
                    topology=molecule.to_topology(),
                    **kwargs,
                )["Electrostatics"].charges.values()
            ],
            unit.elementary_charge,
        )

    def __getitem__(self, val: str | ParameterHandler) -> ParameterHandler:
        """
        Syntax sugar for lookikng up a ParameterHandler. Note that only
        string-based lookups are currently supported.
        """
        if isinstance(val, str):
            if val in self._parameter_handlers:
                return self.get_parameter_handler(val)
            else:
                raise KeyError(f"Parameter handler with name '{val}' not found.")
        elif isinstance(val, ParameterHandler) or issubclass(val, ParameterHandler):
            raise NotImplementedError

    def __hash__(self) -> int:
        """Deterministically hash a ForceField object

        Notable behavior:
          * `author` and `date` are stripped from the ForceField
          * `id` and `parent_id` are stripped from each ParameterType"""
        import copy

        # Completely re-constructing the force field may be overkill
        # compared to deepcopying and modifying, but is not currently slow
        ff_copy = ForceField()
        ff_copy.date = ""
        ff_copy.author = ""

        param_attrs_to_strip = ["_id", "_parent_id"]

        for handler_name in self.registered_parameter_handlers:
            handler = copy.deepcopy(self.get_parameter_handler(handler_name))

            for param in handler._parameters:
                for attr in param_attrs_to_strip:
                    # param.__dict__.pop(attr, None) may be faster
                    # https://stackoverflow.com/a/42303681/4248961
                    if hasattr(param, attr):
                        delattr(param, attr)

            ff_copy.register_parameter_handler(handler)

        return hash(ff_copy.to_string(discard_cosmetic_attributes=True))
