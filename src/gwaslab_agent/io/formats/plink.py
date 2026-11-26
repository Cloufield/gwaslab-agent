from __future__ import annotations

import os
from collections.abc import Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from mmap import ACCESS_READ, mmap
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import List, Literal, Optional, Tuple

import numpy as np
import pandas as pd

from gwaslab_agent.common.errors import DependencyError, InputError, OpError, UsageError
from gwaslab_agent.common.extras import missing_extra
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.files import publish_new_files
from gwaslab_agent.common.process import run_process
from gwaslab_agent.common.tools import require_tool

# PLINK file suffix definitions
from gwaslab_agent.io.formats.contigs import PLINK_SUFFIXES as PLINK_SUFFIXES

PlinkFormat = Literal["bfile", "pfile"]
_FILESET_SUFFIXES = {"bfile": (".bed", ".bim", ".fam"), "pfile": (".pgen", ".pvar", ".psam")}


def _companion(prefix: Path, suffix: str) -> Path:
    return prefix.with_name(prefix.name + suffix)


@dataclass(frozen=True)
class PlinkFiles:
    """Paths to the three components of a PLINK binary fileset."""

    prefix: Path
    fmt: PlinkFormat
    genotypes: Path
    variants: Path
    samples: Path


def resolve_plink_files(path: str | Path, *, fmt: PlinkFormat | None = None) -> PlinkFiles:
    """Resolve a PLINK prefix or binary filename and require its sidecars."""
    prefix = Path(path).expanduser().absolute()
    if fmt is not None and fmt not in _FILESET_SUFFIXES:
        raise UsageError("PLINK format must be 'bfile' or 'pfile'.")
    binary_fmt = {".bed": "bfile", ".pgen": "pfile"}.get(prefix.suffix)
    if binary_fmt is not None:
        if fmt is not None and fmt != binary_fmt:
            raise UsageError(f"{prefix.suffix} conflicts with PLINK format {fmt!r}.")
        fmt = binary_fmt
        prefix = prefix.with_suffix("")
    if fmt is None:
        candidates = [kind for kind, suffixes in _FILESET_SUFFIXES.items()
                      if _companion(prefix, suffixes[0]).is_file()]
        if len(candidates) != 1:
            if candidates:
                raise UsageError(f"Both PLINK formats exist for {prefix}. Specify fmt or the binary filename.")
            raise InputError(f"No .bed or .pgen file found for {prefix}.")
        fmt = candidates[0]
    binary, variants, samples = (_companion(prefix, ext) for ext in _FILESET_SUFFIXES[fmt])
    if fmt == "pfile" and not variants.is_file():
        compressed = _companion(prefix, ".pvar.zst")
        if compressed.is_file():
            variants = compressed
    missing = [str(file) for file in (binary, variants, samples) if not file.is_file()]
    if missing:
        raise InputError(f"Missing PLINK files: {', '.join(missing)}")
    return PlinkFiles(prefix, fmt, binary, variants, samples)


def read_pvar_assembly_labels(path) -> list[str]:
    """Read explicitly declared assembly labels from a PVAR metadata header."""
    from gwaslab_agent.io.formats.compress import open_text

    builds = []
    with open_text(path) as stream:
        for line in stream:
            if not line.startswith("##"):
                break
            key, _, value = line[2:].strip().partition("=")
            if key in ("assembly", "reference") and value:
                builds.append(value)
    return builds


def _plink_indices(indices: Sequence[int] | None, count: int, axis: str, *, allow_empty=False) -> np.ndarray | None:
    if indices is None:
        return None
    values = np.asarray(indices)
    if allow_empty and values.shape == (0,):
        return values.astype(np.uint32)
    if (values.ndim != 1 or not values.size or values.dtype.kind not in "iu"
            or np.any(values < 0) or np.any(values >= count)
            or np.any(values[1:] <= values[:-1])):
        raise UsageError(f"{axis} indices must be nonempty, increasing, unique integers in [0, {count}).")
    return values.astype(np.uint32)


@dataclass(frozen=True)
class _PackedBedReader:
    mapping: mmap
    variant_count: int
    sample_count: int
    subset: np.ndarray | None

    @property
    def stride(self) -> int:
        count = self.sample_count if self.subset is None else len(self.subset)
        return 3 * ((count + 63) // 64)

    def read(self, variant_indices, *, out=None):
        """Return variant-major uint64 words, with called, heterozygous and A1-homozygous masks per 64 samples."""
        from gwaslab_agent.io.formats import _packed_bed

        indices = _plink_indices(variant_indices, self.variant_count, "Variant", allow_empty=True)
        if indices is None:
            indices = np.arange(self.variant_count, dtype=np.uint32)
        if out is None:
            out = np.empty((len(indices), self.stride), dtype=np.uint64)
        elif not isinstance(out, np.ndarray) or out.dtype != np.uint64:
            raise UsageError("Packed BED output must be a uint64 NumPy array")
        _packed_bed.unpack(self.mapping, indices, self.subset, out, self.sample_count)
        return out


@contextmanager
def open_packed_bed_reader(files, *, sample_count, variant_count, sample_indices=None):
    """Map a validated variant-major BED once for repeated packed reads."""
    if files.fmt != "bfile":
        raise UsageError("Packed BED reads require a BED fileset")
    if sample_count < 1:
        raise InputError("Packed BED reads require at least one reference sample")
    samples = _plink_indices(sample_indices, sample_count, "Sample", allow_empty=True)
    if samples is not None and len(samples) == sample_count:
        samples = None
    expected_bytes = 3 + variant_count * ((sample_count + 3) // 4)
    with files.genotypes.open("rb") as stream:
        if stream.read(3) != b"\x6c\x1b\x01":
            raise InputError(f"Expected a variant-major PLINK BED file: {files.genotypes}")
        if os.fstat(stream.fileno()).st_size != expected_bytes:
            raise InputError(f"BED file size disagrees with its BIM/FAM dimensions: {files.genotypes}")
        with mmap(stream.fileno(), 0, access=ACCESS_READ) as mapping:
            yield _PackedBedReader(mapping, variant_count, sample_count, samples)


def pgen_may_have_dosages(path: Path) -> bool:
    """Check the PGEN index for stored dosage tracks, conservatively handling other layouts."""
    with path.open("rb") as stream:
        header = stream.read(12)
        if len(header) < 3 or header[:2] != b"\x6c\x1b":
            return True  # The main reader validates the file.
        mode = header[2]
        if mode in (0x01, 0x02):
            return False
        if len(header) != 12 or mode not in (0x10, 0x11):
            return True
        control = header[11]
        record_types = control & 15
        if record_types < 4:
            return False  # Four-bit record types have no dosage bits.
        if record_types >= 8:
            return True

        # Standard byte-wide record types precede the lengths, allele counts
        # and optional provisional-reference flags in each index block.
        count = int.from_bytes(header[3:7], "little")
        block_size = 1 << 16
        blocks = (count + block_size - 1) // block_size
        stream.seek(12 + blocks * 8)
        record_length_bytes = 1 + (record_types & 3)
        allele_count_bytes = (control >> 4) & 3
        for start in range(0, count, block_size):
            size = min(block_size, count - start)
            types = stream.read(size)
            if len(types) != size or (np.frombuffer(types, dtype=np.uint8) & 0x60).any():
                return True
            flags_bytes = (size + 7) // 8 if control >> 6 == 3 else 0
            stream.seek(size * (record_length_bytes + allele_count_bytes) + flags_bytes, os.SEEK_CUR)
        return False


@contextmanager
def _open_plink_genotypes(files, sample_count, sample_subset):
    try:
        import pgenlib
    except ImportError as exc:
        raise missing_extra("pgenlib") from exc

    with pgenlib.PvarReader(os.fsencode(files.variants), omit_chrom=True, omit_pos=True) as pvar:
        variant_count = pvar.get_variant_ct()
        offsets = pvar.get_allele_idx_offsets() if pvar.get_max_allele_ct() > 2 else None
    with pgenlib.PgenReader(os.fsencode(files.genotypes), raw_sample_ct=sample_count,
                            variant_ct=variant_count, allele_idx_offsets=offsets,
                            sample_subset=sample_subset) as reader:
        yield reader, variant_count


def read_plink_genotypes(
    files: PlinkFiles,
    *,
    sample_count: int,
    variant_indices: Sequence[int] | None,
    sample_indices: Sequence[int] | None,
    dosage: bool,
) -> np.ndarray:
    """Read A1/ALT1 counts or dosages in variant-major order through pgenlib."""
    with open_plink_genotype_reader(files, sample_count=sample_count, sample_indices=sample_indices) as reader:
        return reader.read(variant_indices, dosage=dosage)


@dataclass(frozen=True)
class _PlinkGenotypeReader:
    reader: object
    variant_count: int
    sample_count: int

    def read(self, variant_indices, *, dosage=False):
        variants = _plink_indices(variant_indices, self.variant_count, "Variant")
        dtype = np.float32 if dosage else np.int8
        result = np.empty((self.variant_count if variants is None else len(variants), self.sample_count), dtype=dtype)
        if variants is None:
            read_range = self.reader.read_dosages_range if dosage else self.reader.read_range
            read_range(0, self.variant_count, result)
        else:
            read_list = self.reader.read_dosages_list if dosage else self.reader.read_list
            read_list(variants, result)
        return result

    def count(self, variant_indices):
        """Count 0, 1, 2 and missing hardcalls without decoding a sample matrix."""
        variants = _plink_indices(variant_indices, self.variant_count, "Variant")
        result = np.empty((len(variants), 4), dtype=np.uint32)
        count = self.reader.count
        for variant, row in zip(variants, result, strict=True):
            count(variant, row)
        return result

    def allele_pairs(self, indices):
        indices = _plink_indices(indices, self.variant_count, "Variant")
        alleles = np.empty((len(indices), self.sample_count * 2), dtype=np.int32)
        phase = np.empty((len(indices), self.sample_count), dtype=np.uint8)
        self.reader.read_alleles_and_phasepresent_list(indices, alleles, phase)
        return alleles.reshape(len(indices), self.sample_count, 2), phase

    def haplotype_dosages(self, indices, *, required=False):
        method = getattr(self.reader, "read_phased_dosages_list", None)
        if method is None:
            if required:
                raise DependencyError("PGEN haplotype dosage reads require pgenlib>=0.95.2 (gwaslab-agent[plink])")
            return None
        indices = _plink_indices(indices, self.variant_count, "Variant")
        values = np.empty((len(indices), self.sample_count * 2), dtype=np.float32)
        method(indices, values)
        return values.reshape(len(indices), self.sample_count, 2)

    def diploid_hardcalls(self, indices):
        """Return ALT1 counts and signed heterozygote phase for biallelic variants."""
        if not self.has_hardcall_phase:
            return self.read(indices), None
        alleles, known = self.allele_pairs(indices)
        first, second = alleles[:, :, 0], alleles[:, :, 1]
        counts = np.where(first >= 0, first + second, -9).astype(np.int8)
        phase = np.where((known != 0) & (counts == 1), first - second, 0).astype(np.int8)
        return counts, phase

    @property
    def has_hardcall_phase(self) -> bool:
        return self.reader.hardcall_phase_present()


@contextmanager
def open_plink_genotype_reader(files, *, sample_count, sample_indices=None):
    """Keep the fileset open while reading or counting successive variant selections."""
    samples = _plink_indices(sample_indices, sample_count, "Sample")
    with _open_plink_genotypes(files, sample_count, samples) as (reader, variant_count):
        yield _PlinkGenotypeReader(reader, variant_count, sample_count if samples is None else len(samples))


def plink_input_args(files: PlinkFiles) -> list[str]:
    """CLI input arguments for the resolved fileset."""
    args = [f"--{files.fmt}", str(files.prefix)]
    if files.variants.name.endswith(".pvar.zst"):
        args.append("vzs")
    return args


def write_plink_files(
    files: PlinkFiles,
    *,
    out: str | Path,
    fmt: PlinkFormat,
    filters: Sequence[str],
    threads: int,
    plink2: str | Path,
    log: Log,
) -> PlinkFiles:
    """Apply PLINK 2 filters and publish a new binary fileset."""
    make_flag = {"bfile": "--make-bed", "pfile": "--make-pgen"}.get(fmt)
    if make_flag is None:
        raise UsageError("PLINK format must be 'bfile' or 'pfile'.")
    prefix = Path(out).expanduser().absolute()
    # PLINK may use these alternate sidecars when loading a PGEN fileset.
    extensions = _FILESET_SUFFIXES[fmt]
    protected = extensions + ((".pvar.zst", ".pgen.pgi") if fmt == "pfile" else ())
    for extension in protected:
        target = _companion(prefix, extension)
        if os.path.lexists(target):
            raise FileExistsError(f"PLINK output already exists: {target}")

    prefix.parent.mkdir(parents=True, exist_ok=True)
    executable = os.path.expanduser(os.fspath(plink2))
    args = [executable, *plink_input_args(files)]
    # Stage on the destination filesystem so publishing needs no full genotype copy.
    with TemporaryDirectory(prefix=".gwaslab-plink-", dir=prefix.parent) as directory:
        staged_prefix = Path(directory) / "result"
        process = run_process([*args, *filters, "--threads", str(threads), make_flag,
                               "--out", str(staged_prefix)], check=True)
        log.write(process.output.rstrip(), show_time=False)
        staged = resolve_plink_files(_companion(staged_prefix, extensions[0]), fmt=fmt)
        sources = (staged.variants, staged.samples, staged.genotypes)
        publish_new_files((src, _companion(prefix, src.name[len(staged_prefix.name):])) for src in sources)
    return PlinkFiles(prefix, fmt, *(_companion(prefix, ext) for ext in extensions))


def _process_plink_input_files(chrlist: List[int], 
                               bfile: Optional[str] = None, 
                               pfile: Optional[str] = None, 
                               vcf: Optional[str] = None, 
                               bgen: Optional[str] = None,  
                               sample: Optional[str] = None, 
                               threads: int = 1, 
                               plink_log: str = "", 
                               log: Optional[Log] = None, 
                               overwrite: bool = False, 
                               bgen_mode: str = "ref-first", 
                               convert: str = "bfile", 
                               memory: Optional[int] = None, 
                               load_bim: bool = False,
                               plink: str = "plink",
                               plink2: str = "plink2") -> Tuple[str, str, List[pd.DataFrame], str]:
    """Process input files (bfile,pfile,vcf,bgen) to either PLINK1 bed/bim/fam or PLINK2 pgen/psam/pvar. 
    
Parameters
----------
load_bim : bool, default False
    If True, load BIM/PVAR variant information into ref_bims list.
    If False (default), ref_bims will be an empty list.
    **Important**: Pass load_bim=True to populate ref_bims when using VCF or BGEN inputs.
Returns
-------
ref_file_prefix : prefix for either bfile or pfile.
plink_log : if plink was used, return the log. Otherwise, return an empty string.
ref_bims : if load_bim is True, return bim files as a list of pd.DataFrame. Otherwise, empty list.
filetype : either bfile or pfile.
"""

    # Step 1: Initialize list to store BIM/PVAR dataframes if load_bim is True
    if log is None:
        log = Log()
    ref_bims = []
    
    # Step 2: Determine the input file type and check if it uses wildcard pattern (@)
    # Returns: filetype (bfile/pfile/vcf/bgen), ref_file_prefix, and is_wild_card flag
    # Note: bfile and pfile require no conversion, while vcf and bgen need to be converted
    # File prefix can be single file or wildcard pattern with @ for chromosome-specific files
    filetype, ref_file_prefix, is_wild_card = _check_file_type(bfile,  pfile,  vcf,  bgen, sample)

    # Step 3: Process bfile format (PLINK1 bed/bim/fam)
    # No conversion needed, just validate files exist and optionally load BIM data
    if filetype == "bfile": 
        ref_file_prefix, ref_bims = _process_bfile(chrlist=chrlist,
                                                   ref_file_prefix=ref_file_prefix, 
                                                   ref_bims=ref_bims, 
                                                   is_wild_card=is_wild_card, 
                                                   log=log, 
                                                   load_bim=load_bim)

    # Step 4: Process pfile format (PLINK2 pgen/pvar/psam)
    # No conversion needed, just validate files exist and optionally load PVAR data
    elif filetype == "pfile": 
        ref_file_prefix, ref_bims = _process_pfile(chrlist=chrlist,
                                                   ref_file_prefix=ref_file_prefix, 
                                                   ref_bims=ref_bims, 
                                                   is_wild_card=is_wild_card, 
                                                   log=log, 
                                                   load_bim=load_bim)

    # Step 5: Process VCF format - convert to bfile or pfile using PLINK2
    # VCF files need conversion, so filetype is updated to the target format (convert parameter)
    elif filetype == "vcf": 
        ref_file_prefix, plink_log, ref_bims = _process_vcf(ref_file_prefix=ref_file_prefix, 
                                                            chrlist=chrlist, 
                                                            ref_bims=ref_bims, 
                                                            is_wild_card=is_wild_card, 
                                                            log=log, 
                                                            plink_log=plink_log, 
                                                            threads=threads, 
                                                            convert=convert, 
                                                            memory=memory, 
                                                            overwrite=overwrite, 
                                                            load_bim=load_bim,
                                                            plink=plink,
                                                            plink2=plink2)
        # Update filetype to the converted format (bfile or pfile)
        filetype = convert
    
    # Step 6: Process BGEN format - convert to bfile or pfile using PLINK2
    # BGEN files need conversion, so filetype is updated to the target format (convert parameter)
    elif filetype == "bgen": 
        ref_file_prefix, plink_log, ref_bims = _process_bgen(ref_file_prefix=ref_file_prefix, 
                                                            chrlist=chrlist, 
                                                            bgen_mode=bgen_mode,
                                                            sample=sample,
                                                            ref_bims=ref_bims, 
                                                            is_wild_card=is_wild_card, 
                                                            log=log, 
                                                            plink_log=plink_log, 
                                                            threads=threads, 
                                                            convert=convert, 
                                                            memory=memory, 
                                                            overwrite=overwrite, 
                                                            load_bim=load_bim,
                                                            plink=plink,
                                                            plink2=plink2)
        # Update filetype to the converted format (bfile or pfile)
        filetype = convert
    
    # Step 7: Return processed file prefix, PLINK log (if conversion occurred), 
    #         list of BIM/PVAR dataframes (if load_bim=True), and final filetype
    return ref_file_prefix, plink_log, ref_bims, filetype

def _load_single_bim_to_ref_bims(bpfile_prefix: str, ref_bims: List[pd.DataFrame], log: Log) -> List[pd.DataFrame]:
    bim_path =bpfile_prefix+".bim"
    single_bim = pd.read_csv(bim_path,
                             sep=r"\s+",
                             usecols=[0,1,3,4,5],
                             header=None,
                             dtype={1:"string",0:"category", 3:"int", 4:"string", 5:"string"}).rename(columns={1:"SNPID",0:"CHR_bim",3:"POS_bim",4:"EA_bim",5:"NEA_bim"})
    log.write("   -Variants in ref file: {}".format(len(single_bim))) 
    ref_bims.append(single_bim)
    return ref_bims

def _load_single_pvar_to_ref_bims(bpfile_prefix: str, ref_bims: List[pd.DataFrame], log: Log) -> List[pd.DataFrame]:
    if os.path.exists(bpfile_prefix+".pvar"):
        bim_path =bpfile_prefix+".pvar"
    elif os.path.exists(bpfile_prefix+".pvar.zst"):
        bim_path =bpfile_prefix+".pvar.zst"
    single_bim = pd.read_csv(bim_path,
                             sep=r"\s+",
                             usecols=[0,1,2,3,4],
                             header=None,
                             comment="#",
                             dtype={2:"string",0:"category", 1:"int", 3:"string", 4:"string"}).rename(columns={2:"SNPID",0:"CHR_bim",1:"POS_bim",3:"EA_bim",4:"NEA_bim"})
    log.write("   -Variants in ref file: {}".format(len(single_bim))) 
    ref_bims.append(single_bim)
    return ref_bims

def _check_file_type(bfile: Optional[str] = None,  
                     pfile: Optional[str] = None,  
                     vcf: Optional[str] = None,  
                     bgen: Optional[str] = None, 
                     sample: Optional[str] = None) -> Tuple[str, str, bool]:
    
    is_wild_card = False
    if bfile is None:
        if pfile is None:
            if vcf is None:
                if (bgen is None) or (sample is None):
                    raise UsageError("Provide a bfile, pfile, VCF or BGEN reference. BGEN also requires a sample file.")
                else:
                    if _has_chr_placeholder(bgen):
                        is_wild_card = True
                    return "bgen",  bgen, is_wild_card
            else:
                if _has_chr_placeholder(vcf):
                    is_wild_card = True
                return "vcf",  vcf, is_wild_card
        else:
            if _has_chr_placeholder(pfile):
                is_wild_card = True
            return "pfile",  pfile, is_wild_card
    else:
        if _has_chr_placeholder(bfile):
            is_wild_card = True
        return "bfile",  bfile, is_wild_card
    
from gwaslab_agent.io.files import chr_path as _chr_path, has_chr_placeholder as _has_chr_placeholder  # noqa: E402


def _process_bfile(chrlist: List[int], ref_file_prefix: str, ref_bims: List[pd.DataFrame], is_wild_card: bool, log: Log, load_bim: bool = False) -> Tuple[str, List[pd.DataFrame]]:
    if is_wild_card==False:
        is_bim_exist = os.path.exists(ref_file_prefix+".bim")
        is_bed_exist = os.path.exists(ref_file_prefix+".bed")
        is_fam_exist = os.path.exists(ref_file_prefix+".fam")
        if not (is_bim_exist and is_bed_exist  and is_fam_exist):
            raise InputError("PLINK bfiles are missing : {} ".format(ref_file_prefix))
        if load_bim==True:  
            ref_bims = _load_single_bim_to_ref_bims(ref_file_prefix, ref_bims, log)    
        log.write(" -Single PLINK bfile as LD reference panel: {}".format(ref_file_prefix))   

    else:
        for i in chrlist:
            single_chr_ref_file_prefix = _chr_path(ref_file_prefix, i)
            is_bim_exist = os.path.exists(single_chr_ref_file_prefix+".bim")
            is_bed_exist = os.path.exists(single_chr_ref_file_prefix+".bed")
            is_fam_exist = os.path.exists(single_chr_ref_file_prefix+".fam")
            if not (is_bim_exist and is_bed_exist  and  is_fam_exist):
                raise InputError("PLINK bfiles for CHR {} are missing: {}".format(i, single_chr_ref_file_prefix))
            if load_bim==True:  
                ref_bims = _load_single_bim_to_ref_bims(single_chr_ref_file_prefix, ref_bims, log)    
        log.write(" -Split PLINK bfiles for each CHR as LD reference panel: {}".format(ref_file_prefix))  

    return ref_file_prefix, ref_bims

def _process_pfile(chrlist: List[int], ref_file_prefix: str, ref_bims: List[pd.DataFrame], is_wild_card: bool, log: Log, load_bim: bool = False) -> Tuple[str, List[pd.DataFrame]]:
    if is_wild_card==False:
        is_bim_exist = os.path.exists(ref_file_prefix+".pvar") or os.path.exists(ref_file_prefix+".pvar.zst")
        is_bed_exist = os.path.exists(ref_file_prefix+".pgen")
        is_fam_exist = os.path.exists(ref_file_prefix+".psam")
        if not (is_bim_exist and is_bed_exist  and is_fam_exist):
            raise InputError("PLINK pfiles are missing : {} ".format(ref_file_prefix))
        if load_bim==True:  
            ref_bims = _load_single_pvar_to_ref_bims(ref_file_prefix, ref_bims, log) 
        log.write(" -Single PLINK bfile as LD reference panel: {}".format(ref_file_prefix))   
    else:
        for i in chrlist:
            single_chr_ref_file_prefix = _chr_path(ref_file_prefix, i)
            is_bim_exist = os.path.exists(single_chr_ref_file_prefix+".pvar") or os.path.exists(single_chr_ref_file_prefix+".pvar.zst")
            is_bed_exist = os.path.exists(single_chr_ref_file_prefix+".pgen")
            is_fam_exist = os.path.exists(single_chr_ref_file_prefix+".psam")
            if not (is_bim_exist and is_bed_exist  and  is_fam_exist):
                raise InputError("PLINK pfiles for CHR {} are missing: {}".format(i, single_chr_ref_file_prefix))
            if load_bim==True:  
                ref_bims = _load_single_pvar_to_ref_bims(single_chr_ref_file_prefix, ref_bims, log)  
        log.write(" -Split PLINK pfiles for each CHR as LD reference panel: {}".format(ref_file_prefix))  
  
    return ref_file_prefix, ref_bims

def _process_vcf(
    ref_file_prefix: str,
    chrlist: List[int],
    ref_bims: List[pd.DataFrame],
    is_wild_card: bool,
    log: Log,
    plink_log: str,
    threads: int = 1,
    convert: str = "bfile",
    memory: Optional[int] = None,
    overwrite: bool = False,
    load_bim: bool = False,
    plink: str = "plink",
    plink2: str = "plink2"
) -> Tuple[str, str, List[pd.DataFrame]]:
    log.write(" -Processing VCF : {}...".format(ref_file_prefix))
    
    #check plink version
    require_tool(plink2, "PLINK2", log=log)
    
    # file path prefix to return
    if is_wild_card==True:
        ref_file_prefix_converted = ref_file_prefix.replace(".vcf.gz","")
    else:
        ref_file_prefix_converted = ref_file_prefix.replace(".vcf.gz","") + ".@"

    for i in chrlist:
    # for each chr    
        log.write("  -Processing VCF for CHR {}...".format(i))
        
        # if multiple bfiles
        if is_wild_card==True:
            vcf_to_load = _chr_path(ref_file_prefix, i)
             # output bpfile prefix for each chr : chr to chr
            bpfile_prefix = vcf_to_load.replace(".vcf.gz","")
        else:
            vcf_to_load = ref_file_prefix
             # output bpfile prefix for each chr : all to chr
            bpfile_prefix = vcf_to_load.replace(".vcf.gz","") + ".{}".format(i)

        
        #check if the file exists
        if convert=="bfile":
            is_file_exist = os.path.exists(bpfile_prefix+".bed")
            make_flag = "--make-bed"
        else:
            is_file_exist = os.path.exists(bpfile_prefix+".pgen")
            make_flag = "--make-pgen vzs"
        
        # figure memory
        if memory is not None:
            memory_flag = "--memory {}".format(memory)  
        else:
            memory_flag = ""
        
        #if not existing or overwrite is True
        conversion_success = True
        if (not is_file_exist) or overwrite:
            script_vcf_to_bfile = """
            {} \
                --vcf {} \
                --chr {} \
                {} \
                --rm-dup force-first \
                --threads {} {}\
                --out {}
            """.format(plink2,
                        vcf_to_load, 
                       i, 
                       make_flag,
                       threads, memory_flag,
                       bpfile_prefix)
        
            # execute conversion
            try:
                if convert=="bfile":
                    log.write("  -Converting VCF to bfile: {}.bim/bed/fam...".format(bpfile_prefix))
                else:
                    log.write("  -Converting VCF to pfile: {}.pgen/pvar/psam...".format(bpfile_prefix))
                output = run_process(script_vcf_to_bfile, check=True).output
                plink_log+=output + "\n"
                # Verify conversion succeeded by checking if output file exists
                if convert=="bfile":
                    conversion_success = os.path.exists(bpfile_prefix+".bed")
                else:
                    conversion_success = os.path.exists(bpfile_prefix+".pgen")
                # Read PLINK log file if it exists
                plink_log_file = bpfile_prefix + ".log"
                if os.path.exists(plink_log_file):
                    with open(plink_log_file, 'r') as f:
                        plink_log += f.read() + "\n"
            except OpError as e:
                log.write(str(e))
                conversion_success = False
                # Try to read PLINK log file even on error
                plink_log_file = bpfile_prefix + ".log"
                if os.path.exists(plink_log_file):
                    with open(plink_log_file, 'r') as f:
                        plink_log += f.read() + "\n"
        else:
            log.write("  -Plink {} for CHR {} exists: {}. Skipping...".format(convert ,i, bpfile_prefix))
        
        # Load BIM/PVAR data if requested and conversion was successful
        # Note: load_bim must be True to populate ref_bims, otherwise it remains empty
        if load_bim == True:
            # Only load if file exists (either from successful conversion or pre-existing)
            if convert == "bfile":
                if os.path.exists(bpfile_prefix+".bim"):
                    ref_bims = _load_single_bim_to_ref_bims(bpfile_prefix, ref_bims, log)
                else:
                    log.write("  -Warning: BIM file not found for CHR {}: {}.bim. Skipping load.".format(i, bpfile_prefix))
            else:
                if os.path.exists(bpfile_prefix+".pvar") or os.path.exists(bpfile_prefix+".pvar.zst"):
                    ref_bims = _load_single_pvar_to_ref_bims(bpfile_prefix, ref_bims, log)
                else:
                    log.write("  -Warning: PVAR file not found for CHR {}: {}.pvar. Skipping load.".format(i, bpfile_prefix))
    return ref_file_prefix_converted, plink_log, ref_bims

def _process_bgen(
    ref_file_prefix: str,
    chrlist: List[int],
    ref_bims: List[pd.DataFrame],
    is_wild_card: bool,
    log: Optional[Log] = None,
    plink_log: str = "",
    sample: Optional[str] = None,
    bgen_mode: str = "ref-first",
    threads: int = 1,
    convert: str = "bfile",
    memory: Optional[int] = None,
    overwrite: bool = False,
    load_bim: bool = False,
    plink: str = "plink",
    plink2: str = "plink2"
) -> Tuple[str, str, List[pd.DataFrame]]:
    if log is None:
        log = Log()
    log.write(" -Processing BGEN files : {}...".format(ref_file_prefix))
    
    #check plink version
    require_tool(plink2, "PLINK2", log=log)
    
    # file path prefix to return
    if is_wild_card==True:
        ref_file_prefix_converted = ref_file_prefix.replace(".bgen","")
    else:
        ref_file_prefix_converted = ref_file_prefix.replace(".bgen","") + ".@"

    for i in chrlist:
    # for each chr    
        log.write("  -Processing BGEN for CHR {}...".format(i))
        
        # if multiple bfiles
        if is_wild_card==True:
            bgen_to_load = _chr_path(ref_file_prefix, i)
            bpfile_prefix = bgen_to_load.replace(".bgen","")
        else:
            bgen_to_load = ref_file_prefix
            bpfile_prefix = bgen_to_load.replace(".bgen","") + ".{}".format(i)
        
        #check if the file exists
        if convert=="bfile":
            is_file_exist = os.path.exists(bpfile_prefix+".bed")
            make_flag = "--make-bed"
        else:
            is_file_exist = os.path.exists(bpfile_prefix+".pgen")
            make_flag = "--make-pgen vzs"
        
        #figure out sample file
        if sample is not None:
            if sample=="auto":
                sample_flag = "--sample {}.sample".format(bpfile_prefix)
            else:
                sample_flag = "--sample {}".format(sample)
        else:
            sample_flag=""
        
        # figure memory
        if memory is not None:
            memory_flag = "--memory {}".format(memory)  
        else:
            memory_flag = ""

        #if not existing or overwrite is True
        conversion_success = True
        if (not is_file_exist) or overwrite:
            script_vcf_to_bfile = """
            {} \
                --bgen {} {} {}\
                --chr {} \
                {} \
                --rm-dup force-first \
                --threads {} {}\
                --out {}
            """.format(plink2,bgen_to_load, bgen_mode, sample_flag,
                       i, 
                       make_flag,
                       threads, memory_flag,
                       bpfile_prefix)
            # execute conversion
            try:
                if convert=="bfile":
                    log.write("  -Converting BGEN to bfile: {}.bim/bed/fam...".format(bpfile_prefix))
                else:
                    log.write("  -Converting BGEN to pfile: {}.pgen/pvar/psam...".format(bpfile_prefix))
                output = run_process(script_vcf_to_bfile, check=True).output
                plink_log+=output + "\n"
                # Verify conversion succeeded by checking if output file exists
                if convert=="bfile":
                    conversion_success = os.path.exists(bpfile_prefix+".bed")
                else:
                    conversion_success = os.path.exists(bpfile_prefix+".pgen")
                # Read PLINK log file if it exists
                plink_log_file = bpfile_prefix + ".log"
                if os.path.exists(plink_log_file):
                    with open(plink_log_file, 'r') as f:
                        plink_log += f.read() + "\n"
            except OpError as e:
                log.write(str(e))
                conversion_success = False
                # Try to read PLINK log file even on error
                plink_log_file = bpfile_prefix + ".log"
                if os.path.exists(plink_log_file):
                    with open(plink_log_file, 'r') as f:
                        plink_log += f.read() + "\n"
        else:
            log.write("  -PLINK {} for CHR {} exists. Skipping...".format(convert ,i))
        
        # Load BIM/PVAR data if requested and conversion was successful
        # Note: load_bim must be True to populate ref_bims, otherwise it remains empty
        if load_bim == True:
            # Only load if file exists (either from successful conversion or pre-existing)
            if convert == "bfile":
                if os.path.exists(bpfile_prefix+".bim"):
                    ref_bims = _load_single_bim_to_ref_bims(bpfile_prefix, ref_bims, log)
                else:
                    log.write("  -Warning: BIM file not found for CHR {}: {}.bim. Skipping load.".format(i, bpfile_prefix))
            else:
                if os.path.exists(bpfile_prefix+".pvar") or os.path.exists(bpfile_prefix+".pvar.zst"):
                    ref_bims = _load_single_pvar_to_ref_bims(bpfile_prefix, ref_bims, log)
                else:
                    log.write("  -Warning: PVAR file not found for CHR {}: {}.pvar. Skipping load.".format(i, bpfile_prefix))
    return ref_file_prefix_converted, plink_log, ref_bims
