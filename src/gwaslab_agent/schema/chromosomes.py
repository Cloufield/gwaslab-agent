"""Chromosome and sex chromosome information for common species used in GWAS.
"""
import json
from functools import lru_cache
from typing import Optional, Dict, List, Union, Tuple
from gwaslab_agent.common.package_data import DATA_DIR
from gwaslab_agent.common.log import Log

class Chromosomes:
    """Class to manage chromosome numbers and sex chromosomes for common species.
    Uses self.chromosomes to store all chromosome identifiers.
"""
    
    # Species chromosome data: (num_autosomes, sex_chromosomes, has_mitochondrial)
    # sex_chromosomes can be empty list, ["X", "Y"], or ["Z", "W"]
    _SPECIES_DATA = {
        "homo sapiens": (22, ["X", "Y"], True),
        "human": (22, ["X", "Y"], True),
        "mus musculus": (19, ["X", "Y"], True),
        "mouse": (19, ["X", "Y"], True),
        "rattus norvegicus": (20, ["X", "Y"], True),
        "rat": (20, ["X", "Y"], True),
        "gallus gallus": (28, ["Z", "W"], True),
        "chicken": (28, ["Z", "W"], True),
        "danio rerio": (25, [], True),
        "zebrafish": (25, [], True),
        "drosophila melanogaster": (None, ["X", "Y"], True),  # Special case: autosomes are ["2", "3", "4"]
        "fruit fly": (None, ["X", "Y"], True),
        "sus scrofa": (18, ["X", "Y"], True),
        "pig": (18, ["X", "Y"], True),
        "bos taurus": (29, ["X", "Y"], True),
        "cattle": (29, ["X", "Y"], True),
        "cow": (29, ["X", "Y"], True),
        "canis lupus familiaris": (38, ["X", "Y"], True),
        "dog": (38, ["X", "Y"], True),
        "equus caballus": (31, ["X", "Y"], True),
        "horse": (31, ["X", "Y"], True),
        "oryza sativa": (12, [], True),
        "rice": (12, [], True),
        "arabidopsis thaliana": (None, [], True),  # Special case: autosomes are ["1", "2", "3", "4", "5"]
        "arabidopsis": (None, [], True),
    }
    
    def __init__(self, species="homo sapiens"):
        """Initialize chromosome information for a given species.
        
Parameters
----------
species : str, default "homo sapiens"
    Species name (case-insensitive)
"""
        self.species = canonical_species(species)
        self.chromosomes = list()
        self.autosomes = list()
        self.sex_chromosomes = list()
        self.mitochondrial = None
        
        self._initialize_species_data()
    
    def _initialize_species_data(self):
        """Initialize chromosome data based on species.
"""
        species_key = self.species
        
        num_autosomes, sex_chr_list, has_mt = self._SPECIES_DATA[species_key]
        
        # Set autosomes
        if num_autosomes is None:
            # Special cases with non-sequential autosomes
            if species_key in ["drosophila melanogaster", "fruit fly"]:
                self.autosomes = ["2", "3", "4"]
            elif species_key in ["arabidopsis thaliana", "arabidopsis"]:
                self.autosomes = ["1", "2", "3", "4", "5"]
            else:
                self.autosomes = []
        else:
            self.autosomes = [str(i) for i in range(1, num_autosomes + 1)]
        
        # Set sex chromosomes
        self.sex_chromosomes = sex_chr_list.copy()
        
        # Set mitochondrial
        self.mitochondrial = "MT" if has_mt else None
        
        # Build complete chromosome list
        self.chromosomes = self.autosomes.copy()
        if self.sex_chromosomes:
            self.chromosomes.extend(self.sex_chromosomes)
        if self.mitochondrial:
            self.chromosomes.append(self.mitochondrial)
    
    def xymt_numbers(self):
        """Numbers of the first sex chromosome, the second and MT: ``(s, s + 1, s + 2)``.

        ``s`` follows the last numbered autosome and is at least 23, so human, mouse, rat and
        pig keep X/Y/MT = 23/24/25 while species with 23 or more autosomes get numbers no
        autosome uses (chicken Z/W/MT = 29/30/31, zebrafish MT = 28, dog 39/40/41).
        """
        numbered = [int(a) for a in self.autosomes if a.isdigit()]
        start = max(23, max(numbered) + 1 if numbered else 23)
        return (start, start + 1, start + 2)

    def get_sex_chromosomes_numeric(self, xymt_num=None):
        """Get sex chromosomes as numeric values (for compatibility with existing code).
        
Parameters
----------
xymt_num : sequence of int, optional
    Numbers of the two sex chromosomes and MT; :meth:`xymt_numbers` by default
    (human: 23, 24, 25)
Returns
-------
        list
            List of numeric sex chromosome identifiers
"""
        if xymt_num is None:
            xymt_num = self.xymt_numbers()
        if len(self.sex_chromosomes) >= 2:
            return [xymt_num[0], xymt_num[1]]  # First two sex chromosomes
        elif len(self.sex_chromosomes) == 1:
            return [xymt_num[0]]  # Single sex chromosome
        else:
            return []
    
    def get_all_sex_chromosomes_numeric(self, xymt_num=None):
        """Get all non-autosomal chromosomes (sex + mitochondrial) as numeric values.
        
Parameters
----------
xymt_num : sequence of int, optional
    Numbers of the two sex chromosomes and MT; :meth:`xymt_numbers` by default
    (human: 23, 24, 25)
Returns
-------
        list
            List of numeric non-autosomal chromosome identifiers
"""
        if xymt_num is None:
            xymt_num = self.xymt_numbers()
        sex_chr_numeric = self.get_sex_chromosomes_numeric(xymt_num)
        if self.mitochondrial:
            return sex_chr_numeric + [xymt_num[2]]  # Add MT
        return sex_chr_numeric
    
    def get_chromosome_mappings(self, xymt_num=None):
        """Get chromosome mappings as tuples (label, numeric_value) for x, y, mt.
        
Parameters
----------
xymt_num : sequence of int, optional
    Numbers of the two sex chromosomes and MT; :meth:`xymt_numbers` by default
    (human: 23, 24, 25)
Returns
-------
        tuple
            (x_tuple, y_tuple, mt_tuple) where each tuple is (label, numeric_value)
"""
        sex_chr_numeric = self.get_sex_chromosomes_numeric(xymt_num)
        all_sex_chr_numeric = self.get_all_sex_chromosomes_numeric(xymt_num)
        
        # Get x mapping (first sex chromosome)
        if len(self.sex_chromosomes) >= 1:
            x = (self.sex_chromosomes[0], sex_chr_numeric[0] if len(sex_chr_numeric) > 0 else 23)
        else:
            x = ("X", 23)  # Default, won't be used if no sex chromosomes
        
        # Get y mapping (second sex chromosome)
        if len(self.sex_chromosomes) >= 2:
            y = (self.sex_chromosomes[1], sex_chr_numeric[1] if len(sex_chr_numeric) > 1 else 24)
        else:
            y = ("Y", 24)  # Default, won't be used if only one or no sex chromosomes
        
        # Get mt mapping (mitochondrial)
        if self.mitochondrial:
            mt_num = all_sex_chr_numeric[-1] if len(all_sex_chr_numeric) > len(sex_chr_numeric) else 25
            mt = (self.mitochondrial, mt_num)
        else:
            mt = ("MT", 25)  # Default, won't be used if no mitochondrial
        
        return x, y, mt
    
    def get_min_chromosome(self):
        """Get the minimum autosome number.
        
Returns
-------
        int
            Minimum autosome number, defaults to 1 if no autosomes
"""
        if not self.autosomes:
            return 1
        
        try:
            numeric_autosomes = [int(a) for a in self.autosomes if a.isdigit()]
            return min(numeric_autosomes) if numeric_autosomes else 1
        except ValueError:
            return 1
    
    def is_sex_chromosome(self, chrom):
        """Check if a chromosome identifier is a sex chromosome.
        
Parameters
----------
chrom : str or int
    Chromosome identifier
Returns
-------
        bool
            True if chromosome is a sex chromosome
"""
        chrom_str = str(chrom).upper()
        return chrom_str in [c.upper() for c in self.sex_chromosomes]
    
    def is_autosome(self, chrom):
        """Check if a chromosome identifier is an autosome.
        
Parameters
----------
chrom : str or int
    Chromosome identifier
Returns
-------
        bool
            True if chromosome is an autosome
"""
        chrom_str = str(chrom)
        return chrom_str in self.autosomes
    
    def is_mitochondrial(self, chrom):
        """Check if a chromosome identifier is mitochondrial.
        
Parameters
----------
chrom : str or int
    Chromosome identifier
Returns
-------
        bool
            True if chromosome is mitochondrial
"""
        chrom_str = str(chrom).upper()
        return chrom_str == self.mitochondrial.upper() if self.mitochondrial else False
    
    def get_chr_to_number_dict(self, out_chr=False, xymt_num=None, max_chr=200):
        """Create a dictionary mapping chromosome identifiers to numeric representations.
        
Parameters
----------
out_chr : bool, default False
    If True, returns dictionary with string keys and values
xymt_num : sequence of int, optional
    Numbers of the two sex chromosomes and MT; :meth:`xymt_numbers` by default
    (human: 23, 24, 25)
max_chr : int, default 200
    Maximum chromosome number to include in dictionary
Returns
-------
        dict
            Dictionary mapping chromosome identifiers to numeric values or strings
"""
        sex_chr_numeric = self.get_sex_chromosomes_numeric(xymt_num)
        all_sex_chr_numeric = self.get_all_sex_chromosomes_numeric(xymt_num)
        
        if out_chr:
            dic = {str(i): str(i) for i in range(1, max_chr + 1)}
            # Map sex chromosomes
            if len(self.sex_chromosomes) >= 1:
                dic[self.sex_chromosomes[0]] = str(sex_chr_numeric[0]) if len(sex_chr_numeric) > 0 else "23"
            if len(self.sex_chromosomes) >= 2:
                dic[self.sex_chromosomes[1]] = str(sex_chr_numeric[1]) if len(sex_chr_numeric) > 1 else "24"
            # Map mitochondrial
            if self.mitochondrial:
                mt_num = all_sex_chr_numeric[-1] if len(all_sex_chr_numeric) > len(sex_chr_numeric) else 25
                dic[self.mitochondrial] = str(mt_num)
                dic["M"] = str(mt_num)  # Also support "M" as alias
        else:
            dic = {str(i): i for i in range(1, max_chr + 1)}
            # Map sex chromosomes
            if len(self.sex_chromosomes) >= 1:
                dic[self.sex_chromosomes[0]] = sex_chr_numeric[0] if len(sex_chr_numeric) > 0 else 23
            if len(self.sex_chromosomes) >= 2:
                dic[self.sex_chromosomes[1]] = sex_chr_numeric[1] if len(sex_chr_numeric) > 1 else 24
            # Map mitochondrial
            if self.mitochondrial:
                mt_num = all_sex_chr_numeric[-1] if len(all_sex_chr_numeric) > len(sex_chr_numeric) else 25
                dic[self.mitochondrial] = mt_num
                dic["M"] = mt_num  # Also support "M" as alias
        
        return dic
    
    def get_number_to_chr_dict(self, in_chr=False, xymt_num=None, prefix="", max_chr=200):
        """Create a dictionary mapping chromosome numbers to string representations.
        
Parameters
----------
in_chr : bool, default False
    If True, returns dictionary with string keys and values
xymt_num : sequence of int, optional
    Numbers of the two sex chromosomes and MT; :meth:`xymt_numbers` by default
    (human: 23, 24, 25)
prefix : str, default ""
    Optional prefix for chromosome identifiers
max_chr : int, default 200
    Maximum chromosome number to include in dictionary
Returns
-------
        dict
            Dictionary mapping chromosome numbers to string representations
"""
        sex_chr_numeric = self.get_sex_chromosomes_numeric(xymt_num)
        all_sex_chr_numeric = self.get_all_sex_chromosomes_numeric(xymt_num)
        
        if in_chr:
            dic = {str(i): prefix + str(i) for i in range(1, max_chr + 1)}
            # Map sex chromosomes
            if len(self.sex_chromosomes) >= 1:
                dic[str(sex_chr_numeric[0]) if len(sex_chr_numeric) > 0 else "23"] = prefix + self.sex_chromosomes[0]
            if len(self.sex_chromosomes) >= 2:
                dic[str(sex_chr_numeric[1]) if len(sex_chr_numeric) > 1 else "24"] = prefix + self.sex_chromosomes[1]
            # Map mitochondrial
            if self.mitochondrial:
                mt_num = all_sex_chr_numeric[-1] if len(all_sex_chr_numeric) > len(sex_chr_numeric) else 25
                dic[str(mt_num)] = prefix + self.mitochondrial
        else:
            dic = {i: prefix + str(i) for i in range(1, max_chr + 1)}
            # Map sex chromosomes
            if len(self.sex_chromosomes) >= 1:
                dic[sex_chr_numeric[0] if len(sex_chr_numeric) > 0 else 23] = prefix + self.sex_chromosomes[0]
            if len(self.sex_chromosomes) >= 2:
                dic[sex_chr_numeric[1] if len(sex_chr_numeric) > 1 else 24] = prefix + self.sex_chromosomes[1]
            # Map mitochondrial
            if self.mitochondrial:
                mt_num = all_sex_chr_numeric[-1] if len(all_sex_chr_numeric) > len(sex_chr_numeric) else 25
                dic[mt_num] = prefix + self.mitochondrial
        
        return dic
    
    def get_chr_list(self, add_number=False, only_number=False):
        """Generate a list of chromosome identifiers for this species.
        
Parameters
----------
add_number : bool, default False
    If True, include both string and numeric representations
only_number : bool, default False
    If True, return only numeric chromosome numbers
Returns
-------
        list
            List of chromosome identifiers
"""
        if only_number:
            # Return numeric autosomes only
            numeric_autosomes = [int(a) for a in self.autosomes if a.isdigit()]
            return numeric_autosomes if numeric_autosomes else []
        
        chrom_list = self.chromosomes.copy()
        
        if add_number:
            # Add numeric representations for autosomes (1..22 for human)
            numeric_autosomes = [int(a) for a in self.autosomes if a.isdigit()]
            # Also add numeric X/Y/MT (e.g. 23, 24, 25 for human). FASTA titles like
            # chrX are mapped to these via ChromosomeMapper.to_numeric; check_ref and
            # load_and_build_fasta_records require them to be in chromlist_set or sex-chr
            # sequences are never loaded (only string "X" was listed, not int 23).
            numeric_sex_mt = self.get_all_sex_chromosomes_numeric()
            chrom_list = self.chromosomes.copy() + numeric_autosomes + numeric_sex_mt
        
        return chrom_list


@lru_cache(maxsize=None)
def chromosome_words(species: Optional[str] = None) -> Dict[str, int]:
    """Upper-case non-numeric chromosome names of ``species`` -> number (human: X, Y, MT, M)."""
    chroms = Chromosomes(species or "homo sapiens")
    return {k.upper(): int(v) for k, v in chroms.get_chr_to_number_dict().items() if not k.isdigit()}


@lru_cache(maxsize=None)
def non_autosome_numbers(species: Optional[str] = None) -> Tuple[int, ...]:
    """Numbers of the sex chromosomes and MT of ``species`` (human: 23, 24, 25; chicken: 29, 30, 31)."""
    return tuple(Chromosomes(species or "homo sapiens").get_all_sex_chromosomes_numeric())


_HUMAN = ("homo sapiens", "human")
_SPECIES_ALIASES = {
    "human": "homo sapiens", "mouse": "mus musculus", "rat": "rattus norvegicus",
    "chicken": "gallus gallus", "zebrafish": "danio rerio",
    "fruit fly": "drosophila melanogaster", "pig": "sus scrofa",
    "cattle": "bos taurus", "cow": "bos taurus", "dog": "canis lupus familiaris",
    "horse": "equus caballus", "rice": "oryza sativa", "arabidopsis": "arabidopsis thaliana",
}


def species_identity(species: str) -> str:
    """Return the same identity for a scientific name and its supported aliases."""
    name = canonical_species(species)
    return _SPECIES_ALIASES.get(name, name)


def canonical_species(species: Optional[str]) -> str:
    """Species as the chromosome tables name it (lower case, ``_`` as space; ``None`` is human).
    An unknown name raises ``InputError`` instead of giving human chromosome numbers."""
    if species is None or not str(species).strip():
        return "homo sapiens"
    key = " ".join(str(species).strip().lower().replace("_", " ").split())
    if key not in Chromosomes._SPECIES_DATA:
        from gwaslab_agent.common.errors import InputError
        raise InputError(f"unknown species {species!r}; known species: {', '.join(sorted(Chromosomes._SPECIES_DATA))}")
    return key


def require_human(species: Optional[str], op_name: str, **options) -> None:
    """Raise ``InputError`` unless ``species`` is human (``None`` counts as human).

    For ops whose bundled references (HapMap3, LD scores, 1000 Genomes, GWAS Catalog,
    Ensembl genes, the chr6 HLA region) or chromosome loops (1-22) exist for human only.
    With ``options`` (``exclude_hla=True``, ``efo=[...]``), only the options that are on
    need human data.
    """
    on = [f"{k}={v!r}" for k, v in options.items() if v]
    if (on or not options) and species is not None and species.lower() not in _HUMAN:
        from gwaslab_agent.common.errors import InputError

        what = f"{op_name} with {', '.join(on)}" if on else op_name
        raise InputError(f"{what} supports human data only; this study's species is {species!r}")


def get_sex_chromosomes(species: str = "homo sapiens") -> 'Chromosomes':
    """Convenience function to get chromosome information for a species.
    
Parameters
----------
species : str, default "homo sapiens"
    Species name
Returns
-------
Chromosomes
    Chromosomes instance for the specified species
"""
    return Chromosomes(species)


# Species-specific NCBI RefSeq accession ID mappings
# Format: {(species, build_code): {chromosome: ncbi_accession_id, ...}}
# Loaded from JSON file: src/gwaslab_agent/data/chromosomes/chromosomes_nc.json
_NCBI_ACCESSION_IDS = None

def _load_ncbi_accession_ids() -> Dict[Tuple[str, str], Dict[str, str]]:
    """Load NCBI accession IDs from JSON file.
"""
    global _NCBI_ACCESSION_IDS
    if _NCBI_ACCESSION_IDS is not None:
        return _NCBI_ACCESSION_IDS
    
    # Get the path to the JSON file
    json_path = DATA_DIR / "chromosomes" / "chromosomes_nc.json"
    
    try:
        with open(json_path, 'r') as f:
            json_data = json.load(f)
        
        # Convert JSON format {species: {build: {chromosome: accession}}}
        # to code format {(species, build): {chromosome: accession}}
        _NCBI_ACCESSION_IDS = {}
        for species, builds in json_data.items():
            for build, chromosomes in builds.items():
                key = (species.lower(), str(build))
                _NCBI_ACCESSION_IDS[key] = chromosomes.copy()
        
        return _NCBI_ACCESSION_IDS
    except (FileNotFoundError, json.JSONDecodeError, KeyError):
        # Fallback to empty dict if file not found or invalid
        _NCBI_ACCESSION_IDS = {}
        return _NCBI_ACCESSION_IDS

def _get_ncbi_accession_mapping(species: Optional[str], build: str, log: Optional[Log] = None) -> Optional[Dict[str, str]]:
    """Get NCBI RefSeq accession ID mapping for a species and build.
    
Parameters
----------
species : str
    Species name (case-insensitive)
build : str
    Genome build identifier (will be processed to normalized build code)
log : Log, optional
    Logging object
Returns
-------
dict or None
    Dictionary mapping chromosome identifiers to NCBI accession IDs,
    or None if not available
"""
    from gwaslab_agent.schema.build import _process_build

    # Load NCBI accession IDs from JSON if not already loaded
    ncbi_ids = _load_ncbi_accession_ids()
    
    if species is None:
        species = "homo sapiens"
    
    species_lower = species.lower()
    
    # Process build to get normalized build code
    try:
        with (log or Log()).muted():
            processed_build = _process_build(build, log=log or Log(), species=species)
    except (ValueError, KeyError):
        # If build processing fails, try using the original build string
        processed_build = str(build)
    
    # Check if mapping exists
    key = (species_lower, processed_build)
    if key in ncbi_ids:
        return ncbi_ids[key].copy()
    
    # Check for aliases (try both directions)
    species_aliases = {
        "homo sapiens": "human",
        "human": "homo sapiens",
        "mus musculus": "mouse",
        "mouse": "mus musculus",
        "rattus norvegicus": "rat",
        "rat": "rattus norvegicus",
        "gallus gallus": "chicken",
        "chicken": "gallus gallus",
        "danio rerio": "zebrafish",
        "zebrafish": "danio rerio",
        "drosophila melanogaster": "fruit fly",
        "fruit fly": "drosophila melanogaster",
        "sus scrofa": "pig",
        "pig": "sus scrofa",
        "bos taurus": "cattle",
        "cattle": "bos taurus",
        "cow": "bos taurus",
        "canis lupus familiaris": "dog",
        "dog": "canis lupus familiaris",
        "equus caballus": "horse",
        "horse": "equus caballus",
        "oryza sativa": "rice",
        "rice": "oryza sativa",
        "arabidopsis thaliana": "arabidopsis",
        "arabidopsis": "arabidopsis thaliana",
    }
    
    # Try alias
    alias = species_aliases.get(species_lower)
    if alias:
        key = (alias.lower(), processed_build)
        if key in ncbi_ids:
            return ncbi_ids[key].copy()
    
    # Not found - return None (caller should handle this)
    return None

#hard-coded data
def get_chr_to_NC(build: str, inverse: bool = False, species: str = "homo sapiens", log: Optional[Log] = None) -> Dict[str, str]:
    """Create a dictionary mapping chromosome identifiers to NCBI RefSeq accession IDs.
    
Parameters
----------
build : str
    Genome build version (e.g., '19', '38', 'mm10', 'rn6'). Will be normalized based on species.
inverse : bool, default False
    If True, return NCBI ID to chromosome mapping
species : str, default "homo sapiens"
    Species name (case-insensitive). Currently only human mappings are fully supported.
log : Log, optional
    Logging object for warnings
Returns
-------
dict
    Dictionary mapping chromosome identifiers (string) to NCBI accession IDs (string).
    Returns empty dict for unsupported species/build combinations.
"""
    if log is None:
        from gwaslab_agent.common.log import Log
        log = Log()
    
    # Get NCBI accession mapping
    dic = _get_ncbi_accession_mapping(species, build, log=log)
    
    if dic is None:
        # No mapping available for this species/build
        dic = {}
    
    if inverse is True:
        inv_dic = {v: k for k, v in dic.items()}
        return inv_dic
    return dic

def get_NC_to_chr(build: str, species: str = "homo sapiens", log: Optional[Log] = None) -> Dict[str, str]:
    """Create a dictionary mapping NCBI RefSeq accession IDs to chromosome identifiers.
    
Parameters
----------
build : str
    Genome build version (e.g., '19', '38', 'mm10', 'rn6'). Will be normalized based on species.
species : str, default "homo sapiens"
    Species name (case-insensitive). Currently only human mappings are fully supported.
log : Log, optional
    Logging object for warnings
Returns
-------
dict
    Dictionary mapping NCBI accession IDs (string) to chromosome identifiers (string)
"""
    return get_chr_to_NC(build=build, inverse=True, species=species, log=log)


def get_number_to_NC(build: str, inverse: bool = False, species: str = "homo sapiens", log: Optional[Log] = None) -> Dict[Union[int, str], str]:
    """Create a dictionary mapping chromosome numbers (int) to NCBI RefSeq accession IDs (string).
    
Parameters
----------
build : str
    Genome build version (e.g., '19', '38', 'mm10', 'rn6'). Will be normalized based on species.
inverse : bool, default False
    If True, return NCBI ID to chromosome number mapping
species : str, default "homo sapiens"
    Species name (case-insensitive). Currently only human mappings are fully supported.
log : Log, optional
    Logging object for warnings
Returns
-------
dict
    Dictionary mapping chromosome numbers (int) to NCBI accession IDs (string).
    Returns empty dict for unsupported species/build combinations.
"""
    if log is None:
        from gwaslab_agent.common.log import Log
        log = Log()
    
    # Get string-based mapping first
    chr_to_nc = get_chr_to_NC(build=build, inverse=False, species=species, log=log)
    
    if not chr_to_nc:
        # Return empty dict if no mapping available
        return {}
    
    # Convert to number-based mapping
    # Get chromosome to number mapping for this species
    chromosomes_obj = Chromosomes(species=species)
    chr_to_num = chromosomes_obj.get_chr_to_number_dict(out_chr=False)
    
    # Build number to NC mapping
    dic = {}
    for chrom_str, nc_id in chr_to_nc.items():
        # Get numeric value for this chromosome
        if chrom_str in chr_to_num:
            chrom_num = chr_to_num[chrom_str]
            dic[chrom_num] = nc_id
    
    if inverse is True:
        inv_dic = {v: k for k, v in dic.items()}
        return inv_dic
    return dic


def get_NC_to_number(build: str, species: str = "homo sapiens", log: Optional[Log] = None) -> Dict[str, Union[int, str]]:
    """Create a dictionary mapping NCBI RefSeq accession IDs to chromosome numbers (int).
    
Parameters
----------
build : str
    Genome build version (e.g., '19', '38', 'mm10', 'rn6'). Will be normalized based on species.
species : str, default "homo sapiens"
    Species name (case-insensitive). Currently only human mappings are fully supported.
log : Log, optional
    Logging object for warnings
Returns
-------
dict
    Dictionary mapping NCBI accession IDs to chromosome numbers (int)
"""
    return get_number_to_NC(build=build, inverse=True, species=species, log=log)

def get_chr_list(add_number: bool = False, n: int = 25, only_number: bool = False, species: str = "homo sapiens") -> List[Union[str, int]]:
    """Generate a list of chromosome identifiers.
    
Parameters
----------
add_number : bool, default False
    If True, include both string and numeric representations
n : int, default 25
    Maximum chromosome number to include (deprecated, now uses species-specific chromosomes)
only_number : bool, default False
    If True, return only numeric chromosome numbers
species : str, default "homo sapiens"
    Species name (case-insensitive). If provided, uses species-specific chromosomes.
    Otherwise falls back to legacy behavior with n parameter.
Returns
-------
list
    List of chromosome identifiers in string format by default, 
    or numeric format if specified
"""
    # Use Chromosomes class if species is provided (or default to human)
    if species is not None:
        chromosomes_obj = Chromosomes(species=species)
        return chromosomes_obj.get_chr_list(add_number=add_number, only_number=only_number)
    
    # Legacy behavior: fallback to old implementation if species is explicitly None
    chrom_list = [str(i) for i in range(1, n+1)] + ["X", "Y", "M", "MT"]
    
    if add_number:
        chrom_list = [str(i) for i in range(1, n+1)] + ["X", "Y", "M", "MT"] + [i for i in range(1, n+1)]

    if only_number:
        chrom_list = [i for i in range(1, n+1)]
    return chrom_list
def get_chr_to_number(out_chr: bool = False, xymt: Optional[List[str]] = None, xymt_num: Optional[List[int]] = None, species: str = "homo sapiens", max_chr: int = 200) -> Dict[str, Union[int, str]]:
    """Create a dictionary mapping chromosome identifiers to numeric representations.
    
Parameters
----------
out_chr : bool, default False
    If True, returns dictionary with string keys and values
xymt : list, default ["X","Y","MT"]
    List of non-numeric chromosome identifiers (deprecated, now uses species-specific chromosomes)
xymt_num : list, optional
    Numbers for xymt; the species' ``Chromosomes.xymt_numbers()`` by default (human:
    23, 24, 25)
species : str, default "homo sapiens"
    Species name (case-insensitive). If provided, uses species-specific chromosomes.
    Otherwise falls back to legacy behavior with xymt/xymt_num parameters.
max_chr : int, default 200
    Maximum chromosome number to include in dictionary
Returns
-------
dict
    Dictionary mapping chromosome identifiers to numeric values or strings
    depending on the out_chr parameter
"""
    if xymt is None:
        xymt = ["X","Y","MT"]
    # Use Chromosomes class if species is provided (or default to human)
    if species is not None:
        chromosomes_obj = Chromosomes(species=species)
        return chromosomes_obj.get_chr_to_number_dict(out_chr=out_chr, xymt_num=xymt_num, max_chr=max_chr)
    if xymt_num is None:
        xymt_num = [23,24,25]
    
    # Legacy behavior: fallback to old implementation if species is explicitly None
    if out_chr:
        dic = {str(i): str(i) for i in range(1, max_chr + 1)}
        if len(xymt) > 0:
            dic[xymt[0]] = str(xymt_num[0])
        if len(xymt) > 1:
            dic[xymt[1]] = str(xymt_num[1])
        if len(xymt) > 2:
            dic[xymt[2]] = str(xymt_num[2])
    else:
        dic = {str(i): i for i in range(1, max_chr + 1)}
        if len(xymt) > 0:
            dic[xymt[0]] = xymt_num[0]
        if len(xymt) > 1:
            dic[xymt[1]] = xymt_num[1]
        if len(xymt) > 2:
            dic[xymt[2]] = xymt_num[2]
            dic["M"] = xymt_num[2]
    return dic
def get_number_to_chr(in_chr: bool = False, xymt: Optional[List[str]] = None, xymt_num: Optional[List[int]] = None, prefix: str = "", species: str = "homo sapiens", max_chr: int = 200) -> Dict[Union[int, str], str]:
    """Create a dictionary mapping chromosome numbers to string representations.
    
Parameters
----------
in_chr : bool, default False
    If True, returns dictionary with string keys and values
xymt : list, default ["X","Y","MT"]
    List of non-numeric chromosome identifiers (deprecated, now uses species-specific chromosomes)
xymt_num : list, optional
    Numbers for xymt; the species' ``Chromosomes.xymt_numbers()`` by default (human:
    23, 24, 25)
prefix : str, default ""
    Optional prefix for chromosome identifiers
species : str, default "homo sapiens"
    Species name (case-insensitive). If provided, uses species-specific chromosomes.
    Otherwise falls back to legacy behavior with xymt/xymt_num parameters.
max_chr : int, default 200
    Maximum chromosome number to include in dictionary
Returns
-------
dict
    Dictionary mapping chromosome numbers to string representations
"""
    if xymt is None:
        xymt = ["X","Y","MT"]
    # Use Chromosomes class if species is provided (or default to human)
    if species is not None:
        chromosomes_obj = Chromosomes(species=species)
        return chromosomes_obj.get_number_to_chr_dict(in_chr=in_chr, xymt_num=xymt_num, prefix=prefix, max_chr=max_chr)
    if xymt_num is None:
        xymt_num = [23,24,25]
    
    # Legacy behavior: fallback to old implementation if species is explicitly None
    if in_chr:
        dic = {str(i): prefix + str(i) for i in range(1, max_chr + 1)}
        if len(xymt) > 0 and len(xymt_num) > 0:
            dic[str(xymt_num[0])] = prefix + xymt[0]
        if len(xymt) > 1 and len(xymt_num) > 1:
            dic[str(xymt_num[1])] = prefix + xymt[1]
        if len(xymt) > 2 and len(xymt_num) > 2:
            dic[str(xymt_num[2])] = prefix + xymt[2]
    else:
        dic = {i: prefix + str(i) for i in range(1, max_chr + 1)}
        if len(xymt) > 0 and len(xymt_num) > 0:
            dic[xymt_num[0]] = prefix + xymt[0]
        if len(xymt) > 1 and len(xymt_num) > 1:
            dic[xymt_num[1]] = prefix + xymt[1]
        if len(xymt) > 2 and len(xymt_num) > 2:
            dic[xymt_num[2]] = prefix + xymt[2]
    return dic


def refseq_build_codes(contigs, species: str) -> set[str] | None:
    """Return builds compatible with all recognized versioned accessions."""
    species = species_identity(species)
    labels = {str(contig).upper() for contig in contigs}
    by_accession = {}
    for (name, build), accessions in _load_ncbi_accession_ids().items():
        if name == species:
            for accession in labels.intersection(accessions.values()):
                by_accession.setdefault(accession, set()).add(build)
    return set.intersection(*by_accession.values()) if by_accession else None


@lru_cache(maxsize=1)
def non_human_refseq_accessions() -> frozenset[str]:
    """Bundled versioned RefSeq chromosome accessions exclusive to non-human references."""
    human, non_human = set(), set()
    for (species, _), chromosomes in _load_ncbi_accession_ids().items():
        accessions = human if species in _HUMAN else non_human
        accessions.update(
            value.upper() for value in chromosomes.values()
            if value.upper().startswith("NC_") and value.rpartition(".")[2].isdigit()
        )
    return frozenset(non_human - human)


@lru_cache(maxsize=None)
def _contig_aliases(species: str, build_code: str | None) -> dict[str, int]:
    chromosomes = Chromosomes(species)
    maximum = max([int(item) for item in chromosomes.autosomes] + list(non_autosome_numbers(species)))
    aliases = {
        key.upper(): int(value)
        for key, value in chromosomes.get_chr_to_number_dict(max_chr=maximum).items()
    }
    for chrom, accession in _load_ncbi_accession_ids().get((species, build_code), {}).items():
        if chrom.upper() in aliases:
            aliases[accession.upper()] = aliases[chrom.upper()]
    return aliases


def contig_number(label: str, species: str, build_code: str | None = None) -> int | None:
    """Resolve a chromosome alias, keeping unrecognized contigs outside the numeric namespace."""
    key = str(label).strip().upper().removeprefix("CHR")
    return _contig_aliases(species_identity(species), build_code).get(key)


def resolve_contig(label: str, contigs, species: str | None, build_code: str | None = None) -> str | None:
    """Resolve a region's contig to the exact spelling present in a file."""
    from gwaslab_agent.common.errors import InputError

    contigs = tuple(dict.fromkeys(name for name in contigs if isinstance(name, str)))
    if label in contigs:
        return label
    number = contig_number(label, species, build_code) if species is not None else None
    if number is None:
        return None
    matches = [item for item in contigs if contig_number(item, species, build_code) == number]
    if len(matches) > 1:
        raise InputError(f"Ambiguous contig {label!r}: {', '.join(matches)}")
    return next(iter(matches), None)
