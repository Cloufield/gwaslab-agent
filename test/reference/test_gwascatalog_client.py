"""Offline tests for ``gwaslab.reference.gwascatalog.client``.

The client sends every request through ``client.http_get``; the tests replace it with a
fake that answers with canned GWAS Catalog REST API v2 payloads (HAL ``_embedded`` /
``page`` structures) and records the URL, query parameters and timeout of each call.
``requests`` itself is patched to fail, so a test that reaches the network fails.
"""

import json
import os

import pandas as pd
import pytest

import gwaslab.reference.gwascatalog.client as cm
from gwaslab.common.download import NetworkError
from gwaslab.common.log import Log
from gwaslab.reference.gwascatalog.client import (
    GWASCatalogClient,
    _find_v1_cache,
    _merge_catalog_query_params,
    _v2_cache_path,
    fetch_trait_associations_v1,
)

BASE = "https://www.ebi.ac.uk/gwas/rest/api"


# ----------------------------------------------------------------------------- fakes
class FakeResponse:
    def __init__(self, payload=None, status_code=200, url="", text=""):
        self.payload = payload
        self.status_code = status_code
        self.url = url
        self.text = text

    def json(self):
        return self.payload


class FakeHTTP:
    """Stand-in for ``http_get``: answers from a queue (or a function) and records calls."""

    def __init__(self, answers):
        self.answers = answers
        self.calls = []

    def __call__(self, url, params=None, timeout=None, session=None, check=True, **kw):
        self.calls.append({"url": url, "params": dict(params) if params else None,
                           "timeout": timeout, "session": session, "check": check})
        if callable(self.answers):
            answer = self.answers(url, dict(params or {}))
        else:
            answer = self.answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        if isinstance(answer, FakeResponse):
            answer.url = answer.url or url
            return answer
        return FakeResponse(answer, url=url)


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    import requests

    def boom(*a, **k):
        raise AssertionError("test tried to reach the network")

    monkeypatch.setattr(requests, "get", boom)
    monkeypatch.setattr(requests.Session, "get", boom)
    monkeypatch.setattr(cm.time, "sleep", lambda s: None)


@pytest.fixture
def py_to_json(monkeypatch):
    """Write the cache with the json module instead of pandas' ujson.

    Under pytest-cov in this environment ``DataFrame.to_json`` raises
    ``OverflowError('Maximum recursion level reached')``; the file it writes is the same
    ``orient="split"`` layout, so ``pd.read_json`` reads it back unchanged.
    """
    def to_json(self, path, orient="split", **kw):
        assert orient == "split"
        with open(path, "w") as f:
            json.dump(self.to_dict(orient="split"), f, default=str)

    monkeypatch.setattr(pd.DataFrame, "to_json", to_json)


def install(monkeypatch, answers):
    fake = FakeHTTP(answers)
    monkeypatch.setattr(cm, "http_get", fake)
    return fake


def client(**kw):
    return GWASCatalogClient(log=Log(verbose=False), rate_limit_delay=0, **kw)


def page(key, items, number=0, total_pages=1, total_elements=None, size=200):
    """A HAL page as returned by the GWAS Catalog v2 API."""
    return {
        "_embedded": {key: items},
        "_links": {"self": {"href": f"{BASE}/v2/{key}?page={number}"}},
        "page": {"size": size, "totalElements": len(items) if total_elements is None else total_elements,
                 "totalPages": total_pages, "number": number},
    }


def assoc(aid, rs, allele, p, loc, trait="Height", genes=("GENE1",), beta=None, acc="GCST1",
          author="Smith J", pmid="111"):
    return {
        "association_id": aid,
        "snp_effect_allele": [f"{rs}-{allele}"],
        "p_value": p,
        "locations": [loc] if loc is not None else [],
        "reported_trait": [trait],
        "mapped_genes": list(genes),
        "beta": beta,
        "accession_id": acc,
        "first_author": author,
        "pubmed_id": pmid,
    }


# ----------------------------------------------------------------------------- module helpers
def test_merge_catalog_query_params_defaults_and_direction_without_sort():
    assert _merge_catalog_query_params() == {"size": 200}
    # direction is dropped when no sort is given
    assert _merge_catalog_query_params(size=10, direction="asc") == {"size": 10}
    assert _merge_catalog_query_params(size=5, catalog_kwargs={"size": 99, "x": 1}) == {"x": 1, "size": 5}


def test_merge_catalog_query_params_lists_all_reserved_keys():
    with pytest.raises(ValueError, match="efo_trait, page"):
        _merge_catalog_query_params(catalog_kwargs={"page": 1, "efo_trait": "x"})


def test_v2_cache_path_name_and_key(tmp_path):
    p1 = _v2_cache_path(str(tmp_path), "EFO_1", 5e-8, True)
    p2 = _v2_cache_path(str(tmp_path), "EFO_1", 5e-8, True)
    p3 = _v2_cache_path(str(tmp_path), "EFO_1", 5e-8, False)
    p4 = _v2_cache_path(str(tmp_path), "EFO_1", 5e-8, True, catalog_kwargs={"a": 1})
    assert p1 == p2
    assert len({p1, p3, p4}) == 3
    name = os.path.basename(p1)
    assert os.path.dirname(p1) == str(tmp_path)
    assert name.startswith("GWASCatalog_v2_EFO_1_associationsByTraitSummary_text_")
    assert name.endswith(".json")
    # <date>_<8 hex chars>.json
    date, suffix = name[:-5].split("_")[-2:]
    assert len(date) == 8 and date.isdigit()
    assert len(suffix) == 8 and int(suffix, 16) >= 0


# ----------------------------------------------------------------------------- _make_request
def test_init_defaults():
    c = GWASCatalogClient()
    assert c.base_url == BASE
    assert c.timeout == 30
    assert c.rate_limit_delay == pytest.approx(0.067)
    assert isinstance(c.log, Log)


def test_make_request_builds_url_and_passes_params(monkeypatch):
    fake = install(monkeypatch, [{"ok": 1}])
    c = client(timeout=7)
    out = c._make_request("/v2/studies", {"cohort": "UKB"})
    assert out == {"ok": 1}
    call = fake.calls[0]
    assert call["url"] == BASE + "/v2/studies"
    assert call["params"] == {"cohort": "UKB"}
    assert call["timeout"] == 7
    assert call["session"] is c.session
    assert call["check"] is False


def test_make_request_http_error_returns_none_and_warns(monkeypatch):
    install(monkeypatch, [FakeResponse(None, status_code=404, text="Not Found")])
    c = client()
    assert c._make_request("/v2/studies/GCSTX") is None
    warnings = [r["message"] for r in c.log.records if r["level"] == "warning"]
    assert any("404" in m for m in warnings)
    assert any("Not Found" in m for m in warnings)


def test_make_request_network_error_returns_none(monkeypatch):
    install(monkeypatch, [NetworkError("request failed: timeout")])
    c = client()
    assert c._make_request("/v2/associations", {"size": 1}) is None
    assert any("timeout" in r["message"] for r in c.log.records if r["level"] == "warning")


def test_make_request_suppress_logging(monkeypatch):
    install(monkeypatch, [{"a": 1}, {"a": 2}])
    c = client()
    c._make_request("/v2/x", {"p": 1}, suppress_request_logging=True)
    assert not any("Requesting" in r["message"] for r in c.log.records)
    c._make_request("/v2/x", {"p": 1})
    msgs = [r["message"] for r in c.log.records]
    assert any("Requesting: " + BASE + "/v2/x" in m for m in msgs)
    assert any("Parameters: {'p': 1}" in m for m in msgs)


def test_make_request_rate_limit_sleeps(monkeypatch):
    install(monkeypatch, [{}, {}])
    slept = []
    monkeypatch.setattr(cm.time, "sleep", slept.append)
    c = GWASCatalogClient(log=Log(verbose=False), rate_limit_delay=1000.0)
    c._make_request("/v2/a")  # _last_request_time is 0: no wait
    c._make_request("/v2/a")  # immediately after: waits about the full delay
    assert len(slept) == 1
    assert 999.0 < slept[0] <= 1000.0


# ----------------------------------------------------------------------------- pagination
def test_get_all_pages_follows_total_pages_and_stops(monkeypatch):
    pages = [
        page("associations", [{"association_id": 1}, {"association_id": 2}], 0, 3, 5),
        page("associations", [{"association_id": 3}, {"association_id": 4}], 1, 3, 5),
        page("associations", [{"association_id": 5}], 2, 3, 5),
    ]
    fake = install(monkeypatch, pages)
    c = client()
    items = c._get_all_pages("/v2/associations", params={"efo_trait": "Height"}, page_size=2, delay=0)
    assert [i["association_id"] for i in items] == [1, 2, 3, 4, 5]
    assert len(fake.calls) == 3  # no request for a 4th page
    assert [call["params"] for call in fake.calls] == [
        {"efo_trait": "Height", "size": 2, "page": 0},
        {"efo_trait": "Height", "size": 2, "page": 1},
        {"efo_trait": "Height", "size": 2, "page": 2},
    ]
    assert any("Found 5 total items across 3 pages" in r["message"] for r in c.log.records)


def test_get_all_pages_stops_on_error_mid_way(monkeypatch):
    fake = install(monkeypatch, [
        page("snps", [{"rs_id": "rs1"}], 0, 4, 4),
        FakeResponse(None, status_code=500, text="boom"),
    ])
    c = client()
    items = c._get_all_pages("/v2/single-nucleotide-polymorphisms", delay=0)
    assert items == [{"rs_id": "rs1"}]
    assert len(fake.calls) == 2
    assert any("Stopping" in r["message"] for r in c.log.records if r["level"] == "warning")


def test_get_all_pages_no_embedded_returns_empty(monkeypatch):
    # The API omits _embedded when nothing matches
    install(monkeypatch, [{"_links": {}, "page": {"size": 200, "totalElements": 0, "totalPages": 0, "number": 0}}])
    assert client()._get_all_pages("/v2/studies", delay=0) == []


def test_get_all_pages_empty_embedded_dict(monkeypatch):
    install(monkeypatch, [{"_embedded": {}, "page": {"totalPages": 1, "totalElements": 0}}])
    assert client()._get_all_pages("/v2/studies", delay=0) == []


def test_get_all_pages_delay_and_progress_every_20_pages(monkeypatch):
    install(monkeypatch, lambda url, params: page("studies", [{"n": params["page"]}], params["page"], 21, 21))
    slept = []
    monkeypatch.setattr(cm.time, "sleep", slept.append)
    c = client()
    items = c._get_all_pages("/v2/studies", page_size=1, delay=0.5)
    assert [i["n"] for i in items] == list(range(21))
    assert slept.count(0.5) == 21
    msgs = [r["message"] for r in c.log.records]
    assert any("Page 20/21... (20 items)" in m for m in msgs)
    assert any("Page 21/21... (21 items)" in m for m in msgs)
    assert not any("Page 5/21..." in m for m in msgs)


# ----------------------------------------------------------------------------- studies
def test_get_studies_single_accession(monkeypatch):
    fake = install(monkeypatch, [{"accession_id": "GCST000001", "pubmed_id": "17463246"}])
    out = client().get_studies(accession_id="GCST000001")
    assert out == {"accession_id": "GCST000001", "pubmed_id": "17463246"}
    assert fake.calls[0]["url"] == BASE + "/v2/studies/GCST000001"
    assert fake.calls[0]["params"] is None


def test_get_studies_single_accession_not_found(monkeypatch):
    install(monkeypatch, [FakeResponse(None, status_code=404)])
    assert client().get_studies(accession_id="GCSTX") == {}


def test_get_studies_filters_to_params_and_dataframe(monkeypatch):
    payload = page("studies", [
        {"accession_id": "GCST1", "disease_trait": "T2D", "cohort": ["UKB"]},
        {"accession_id": "GCST2", "disease_trait": "T2D", "cohort": ["UKB"]},
    ])
    fake = install(monkeypatch, [payload])
    df = client().get_studies(efo_trait="type 2 diabetes mellitus", disease_trait="T2D", cohort="UKB",
                              full_pvalue_set=True, gxe=False, show_child_traits=False, page=2, size=20)
    assert fake.calls[0]["url"] == BASE + "/v2/studies"
    assert fake.calls[0]["params"] == {
        "efo_trait": "type 2 diabetes mellitus", "disease_trait": "T2D", "cohort": "UKB",
        "full_pvalue_set": True, "gxe": False, "show_child_traits": False, "page": 2, "size": 20,
    }
    assert isinstance(df, pd.DataFrame)
    assert list(df["accession_id"]) == ["GCST1", "GCST2"]
    assert list(df.columns) == ["accession_id", "disease_trait", "cohort"]


def test_get_studies_empty_and_non_embedded(monkeypatch):
    install(monkeypatch, [page("studies", []), {"page": {"totalElements": 0}}, None])
    c = client()
    assert c.get_studies().empty
    assert c.get_studies() == {"page": {"totalElements": 0}}
    # http_get returning a 200 with null body: falls back to {}
    assert c.get_studies() == {}


def test_get_studies_get_all(monkeypatch):
    fake = install(monkeypatch, [
        page("studies", [{"accession_id": "A"}], 0, 2, 2),
        page("studies", [{"accession_id": "B"}], 1, 2, 2),
    ])
    df = client().get_studies(cohort="UKB", get_all=True, page=7, size=3)
    assert list(df["accession_id"]) == ["A", "B"]
    # get_all ignores page/size and uses its own page size
    assert fake.calls[0]["params"] == {"cohort": "UKB", "size": 200, "page": 0}


def test_get_studies_get_all_nothing(monkeypatch):
    install(monkeypatch, [FakeResponse(None, status_code=503)])
    out = client().get_studies(get_all=True)
    assert isinstance(out, pd.DataFrame) and out.empty


# ----------------------------------------------------------------------------- associations
def test_get_associations_params_and_allele_split(monkeypatch):
    payload = page("associations", [
        {"association_id": 10, "snp_effect_allele": ["rs1050316-G"], "p_value": 1e-9},
        {"association_id": 11, "snp_effect_allele": ["rs7903146-T"], "p_value": 2e-12},
    ])
    fake = install(monkeypatch, [payload])
    df = client().get_associations(efo_trait="t2d", efo_id="EFO_0001360", rs_id="rs1050316",
                                   accession_id="GCST1", sort="p_value", direction="asc",
                                   show_child_traits=True, extended_geneset=False, page=0, size=10,
                                   extra_params={"pvalue_max": 1e-8, "skip_me": None})
    assert fake.calls[0]["url"] == BASE + "/v2/associations"
    assert fake.calls[0]["params"] == {
        "efo_trait": "t2d", "efo_id": "EFO_0001360", "rs_id": "rs1050316", "accession_id": "GCST1",
        "sort": "p_value", "direction": "asc", "show_child_traits": True, "extended_geneset": False,
        "pvalue_max": 1e-8, "page": 0, "size": 10,
    }
    assert list(df["variant_rsID"]) == ["rs1050316", "rs7903146"]
    assert list(df["risk_allele_base"]) == ["G", "T"]
    assert list(df["p_value"]) == [1e-9, 2e-12]


def test_get_associations_get_all_uses_size_as_page_size(monkeypatch):
    fake = install(monkeypatch, [page("associations", [{"association_id": 1}])])
    df = client().get_associations(rs_id="rs1", size=50, get_all=True)
    assert fake.calls[0]["params"] == {"rs_id": "rs1", "size": 50, "page": 0}
    assert list(df["association_id"]) == [1]
    assert "variant_rsID" not in df.columns


def test_get_associations_empty_results(monkeypatch):
    install(monkeypatch, [page("associations", []), FakeResponse(None, status_code=400), None])
    c = client()
    assert c.get_associations(rs_id="rs0").empty
    assert c.get_associations(rs_id="rs0") == {}
    assert c.get_associations(get_all=True).empty


def test_associations_to_dataframe_allele_without_dash():
    c = client()
    df = c._associations_to_dataframe([{"snp_effect_allele": ["rs1"]}, {"snp_effect_allele": ["rs2"]}])
    assert "variant_rsID" not in df.columns
    assert c._associations_to_dataframe([]).empty


# ----------------------------------------------------------------------------- variants / traits
def test_get_variants_single_and_list(monkeypatch):
    fake = install(monkeypatch, [
        {"rs_id": "rs1050316", "locations": ["9:10000"]},
        page("snps", [{"rs_id": "rs1"}, {"rs_id": "rs2"}]),
        page("snps", [{"rs_id": "rs3"}]),
        page("snps", []),
        {"_links": {}},
    ])
    c = client()
    assert c.get_variants(rs_id="rs1050316") == {"rs_id": "rs1050316", "locations": ["9:10000"]}
    assert fake.calls[0]["url"] == BASE + "/v2/single-nucleotide-polymorphisms/rs1050316"
    df = c.get_variants(mapped_gene="HBS1L", extended_geneset=True, page=1, size=5)
    assert fake.calls[1]["url"] == BASE + "/v2/single-nucleotide-polymorphisms"
    assert fake.calls[1]["params"] == {"mapped_gene": "HBS1L", "extended_geneset": True, "page": 1, "size": 5}
    assert list(df["rs_id"]) == ["rs1", "rs2"]
    assert list(c.get_variants(mapped_gene="X", get_all=True)["rs_id"]) == ["rs3"]
    assert c.get_variants(mapped_gene="none").empty
    assert c.get_variants() == {"_links": {}}


def test_get_variants_errors(monkeypatch):
    install(monkeypatch, [FakeResponse(None, 404), FakeResponse(None, 404)])
    c = client()
    assert c.get_variants(rs_id="rsX") == {}
    assert c.get_variants(get_all=True).empty


def test_search_traits(monkeypatch):
    fake = install(monkeypatch, [
        page("efoTraits", [{"trait": "COVID-19", "shortForm": "MONDO_0100096"}]),
        page("efoTraits", [{"trait": "a"}], 0, 2, 2),
        page("efoTraits", [{"trait": "b"}], 1, 2, 2),
        page("efoTraits", []),
        FakeResponse(None, 500),
        FakeResponse(None, 500),
    ])
    c = client()
    df = c.search_traits("COVID-19", page=0, size=10)
    assert fake.calls[0]["url"] == BASE + "/v2/efoTraits"
    assert fake.calls[0]["params"] == {"query": "COVID-19", "page": 0, "size": 10}
    assert list(df["shortForm"]) == ["MONDO_0100096"]
    assert list(c.search_traits("x", get_all=True)["trait"]) == ["a", "b"]
    assert c.search_traits("none").empty
    assert c.search_traits("err") == {}
    assert c.search_traits("err", get_all=True).empty


def test_get_trait(monkeypatch):
    fake = install(monkeypatch, [{"shortForm": "EFO_0001360", "trait": "type 2 diabetes mellitus"},
                                 FakeResponse(None, 404)])
    c = client()
    assert c.get_trait("EFO_0001360")["trait"] == "type 2 diabetes mellitus"
    assert fake.calls[0]["url"] == BASE + "/v2/efoTraits/EFO_0001360"
    assert c.get_trait("EFO_missing") == {}


def test_to_dataframe_helpers_empty():
    c = client()
    for f in (c._studies_to_dataframe, c._variants_to_dataframe, c._traits_to_dataframe):
        assert f([]).empty
        assert list(f([{"a": 1}])["a"]) == [1]


# ----------------------------------------------------------------------------- trait helpers
def test_get_all_variants_for_trait(monkeypatch):
    install(monkeypatch, [page("associations", [
        {"snp_effect_allele": ["rs1-A"]},
        {"snp_effect_allele": ["rs2-G"]},
        {"snp_effect_allele": ["rs1-A"]},
        {"snp_effect_allele": ["chr1:100-A"]},
        {"snp_effect_allele": []},
    ])])
    assert client().get_all_variants_for_trait("Height") == {"rs1", "rs2"}


def test_get_all_variants_for_trait_from_list(monkeypatch):
    c = client()
    monkeypatch.setattr(c, "get_associations", lambda **kw: [
        {"snp_effect_allele": ["rs5-C"]}, {"snp_effect_allele": ["x-C"]}, {"snp_effect_allele": []}])
    assert c.get_all_variants_for_trait("Height") == {"rs5"}


def test_get_all_variants_for_trait_no_results(monkeypatch):
    install(monkeypatch, [FakeResponse(None, 500)])
    assert client().get_all_variants_for_trait("none") == set()


def test_get_all_associations_for_trait_sorted(monkeypatch):
    fake = install(monkeypatch, [
        page("associations", [
            {"association_id": 3, "p_value": 1e-8},
            {"association_id": 2, "p_value": 1e-10},
            {"association_id": 1, "p_value": 1e-8},
            {"association_id": "bad", "p_value": "NR"},
            {"association_id": None, "p_value": None},
        ], 0, 1, 5),
    ])
    items = client().get_all_associations_for_trait("Height")
    assert fake.calls[0]["params"] == {"efo_trait": "Height", "size": 40, "page": 0}
    assert [i["association_id"] for i in items] == [2, 1, 3, "bad", None]


def test_get_all_associations_for_trait_unsorted(monkeypatch):
    install(monkeypatch, [page("associations", [{"association_id": 3, "p_value": 1e-8},
                                                {"association_id": 2, "p_value": 1e-10}])])
    items = client().get_all_associations_for_trait("Height", sort_by_pvalue=False)
    assert [i["association_id"] for i in items] == [3, 2]


def test_get_all_genes_for_trait(monkeypatch):
    install(monkeypatch, [page("associations", [
        {"mapped_genes": ["TCF7L2", "KCNJ11, ABCC8"]},
        {"mapped_genes": ["TCF7L2,  "]},
        {"mapped_genes": None},
    ])])
    assert client().get_all_genes_for_trait("t2d") == {"TCF7L2", "KCNJ11", "ABCC8"}


def test_get_all_genes_for_trait_from_list(monkeypatch):
    c = client()
    monkeypatch.setattr(c, "get_associations", lambda **kw: [{"mapped_genes": ["A, B"]}, {"mapped_genes": []}])
    assert c.get_all_genes_for_trait("t") == {"A", "B"}


# ----------------------------------------------------------------------------- sorting / location parsing
def test_sort_associations_df_by_pvalue():
    c = client()
    df = pd.DataFrame({"p_value": ["1e-8", "1e-10", "NR", "1e-8"], "association_id": [5, 9, 1, 2]})
    out = c._sort_associations_df_by_pvalue(df)
    assert list(out["association_id"]) == [9, 2, 5, 1]
    assert out["p_value"].isna().tolist() == [False, False, False, True]
    assert list(out.index) == [0, 1, 2, 3]
    # no p-value column / empty / not a frame: returned unchanged
    nop = pd.DataFrame({"x": [2, 1]})
    assert c._sort_associations_df_by_pvalue(nop) is nop
    empty = pd.DataFrame()
    assert c._sort_associations_df_by_pvalue(empty) is empty
    assert c._sort_associations_df_by_pvalue(None) is None


@pytest.mark.parametrize("loc, expected", [
    (None, (None, None)),
    ("12:111803962", ("12", 111803962)),
    ("chr12:111803962", ("12", 111803962)),
    ("CHRX:5", ("X", 5)),
    ("1:100-200", ("1", 100)),
    (["7:42"], ("7", 42)),
    ([], (None, None)),
    ([123], (None, None)),
    ([("3:9")], ("3", 9)),
    ([{"a": 1}], (None, None)),
    ("nan", (None, None)),
    ("None", (None, None)),
    ("   ", (None, None)),
    ("12", (None, None)),
    ("12:abc", (None, None)),
    ("12:0", (None, None)),
    (5, (None, None)),
])
def test_extract_chr_pos_from_locations(loc, expected):
    assert client()._extract_chr_pos_from_locations(loc) == expected


# ----------------------------------------------------------------------------- get_known_variants_for_trait
EXPECTED_COLS = ["SNPID", "CHR", "POS", "P", "BETA", "SE", "OR", "TRAIT",
                 "REPORT_GENENAME", "PUBMEDID", "AUTHOR", "STUDY"]


def test_known_variants_efo_id_filter_and_columns(monkeypatch, tmp_path):
    fake = install(monkeypatch, [page("associations", [
        assoc(1, "rs1", "A", 1e-9, "1:1000", genes=("G1",), beta=0.5),
        assoc(2, "rs2", "T", 1e-12, "2:2000", trait="BMI"),
        assoc(3, "rs3", "C", 1e-3, "3:3000"),         # p above threshold
        assoc(4, "rs4", "G", 1e-20, None),            # no location
    ], 0, 1, 4)])
    c = client()
    df = c.get_known_variants_for_trait("EFO_0004339", use_cache=False, cache_dir=str(tmp_path))
    assert fake.calls[0]["url"] == BASE + "/v2/associations"
    assert fake.calls[0]["params"] == {"efo_id": "EFO_0004339", "show_child_traits": True, "size": 200, "page": 0}
    assert list(df.columns) == EXPECTED_COLS
    # sorted by p locally: rs2 (1e-12) before rs1 (1e-9); rs3/rs4 dropped
    assert list(df["SNPID"]) == ["rs2", "rs1"]
    assert list(df["CHR"]) == ["2", "1"]
    assert list(df["POS"]) == [2000, 1000]
    assert list(df["P"]) == [1e-12, 1e-9]
    assert list(df["TRAIT"]) == ["BMI", "Height"]
    assert list(df["REPORT_GENENAME"]) == ["GENE1", "G1"]
    assert df["BETA"].iloc[1] == 0.5
    assert list(df["STUDY"]) == ["GCST1", "GCST1"]
    assert list(df["AUTHOR"]) == ["Smith J", "Smith J"]
    assert list(df["PUBMEDID"]) == ["111", "111"]
    assert os.listdir(tmp_path) == []
    msgs = [r["message"] for r in c.log.records]
    assert any("Skipped 1 associations without valid CHR/POS" in m for m in msgs)


@pytest.mark.xfail(strict=True, reason="list-valued mapped_genes / reported_trait are cut to their first "
                                       "element before the ', '.join branch, so REPORT_GENENAME and TRAIT "
                                       "keep only the first gene / trait")
def test_known_variants_joins_all_genes_and_traits(monkeypatch):
    item = assoc(1, "rs1", "A", 1e-9, "1:1000", genes=("G1", "G2"))
    item["reported_trait"] = ["Height", "BMI"]
    install(monkeypatch, [page("associations", [item])])
    df = client().get_known_variants_for_trait("EFO_1", use_cache=False)
    assert df["REPORT_GENENAME"].iloc[0] == "G1, G2"
    assert df["TRAIT"].iloc[0] == "Height, BMI"


@pytest.mark.xfail(strict=True, reason="a cache write failing with an error other than OSError/ValueError "
                                       "(e.g. ujson OverflowError) escapes to the outer except and the "
                                       "retrieved variants are discarded (empty DataFrame returned)")
def test_known_variants_cache_write_failure_keeps_result(monkeypatch, tmp_path):
    def to_json(self, *a, **k):
        raise OverflowError("Maximum recursion level reached")

    monkeypatch.setattr(pd.DataFrame, "to_json", to_json)
    install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    df = client().get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert list(df["SNPID"]) == ["rs1"]


def test_known_variants_unwritable_cache_keeps_result(monkeypatch, tmp_path):
    blocker = tmp_path / "a_file"
    blocker.write_text("x")
    install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    # cache_dir is a file: makedirs raises OSError, which is swallowed
    df = client().get_known_variants_for_trait("EFO_1", cache_dir=str(blocker / "sub"))
    assert list(df["SNPID"]) == ["rs1"]


def test_known_variants_trait_name_uses_efo_trait(monkeypatch, tmp_path):
    fake = install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    df = client().get_known_variants_for_trait("body height", show_child_traits=False, size=50,
                                               use_cache=False, catalog_kwargs={"extended_geneset": True,
                                                                                "pvalue_max": 1e-6})
    assert fake.calls[0]["params"] == {"efo_trait": "body height", "show_child_traits": False,
                                       "extended_geneset": True, "pvalue_max": 1e-6, "size": 50, "page": 0}
    assert list(df["SNPID"]) == ["rs1"]


def test_known_variants_api_sort_warns_and_keeps_order(monkeypatch):
    fake = install(monkeypatch, [page("associations", [
        assoc(1, "rs1", "A", 1e-9, "1:1000"), assoc(2, "rs2", "A", 1e-12, "1:2000")])])
    c = client()
    df = c.get_known_variants_for_trait("EFO_1", sort="p_value", direction="desc", use_cache=False)
    assert fake.calls[0]["params"]["sort"] == "p_value"
    assert fake.calls[0]["params"]["direction"] == "desc"
    assert list(df["SNPID"]) == ["rs1", "rs2"]  # API order kept, no local sort
    assert any("may drop or duplicate" in r["message"] for r in c.log.records if r["level"] == "warning")


def test_known_variants_writes_and_reads_cache(monkeypatch, tmp_path, py_to_json):
    fake = install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    c = client()
    df1 = c.get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    files = os.listdir(tmp_path)
    assert len(files) == 1 and files[0].startswith("GWASCatalog_v2_EFO_1_")
    assert files[0] == os.path.basename(_v2_cache_path(str(tmp_path), "EFO_1", 5e-8, True))
    df2 = c.get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert len(fake.calls) == 1  # second call served from the cache
    assert list(df2["SNPID"]) == ["rs1"]
    assert list(df2["POS"]) == [1000]
    assert list(df2.columns) == list(df1.columns)
    assert any("Loaded 1 variants from cache" in r["message"] for r in c.log.records)


@pytest.mark.xfail(strict=True, reason="CHR is a str ('1') in a fresh result but an int (1) when the "
                                       "same result is loaded from the v2 JSON cache (pd.read_json infers dtypes)")
def test_known_variants_cache_keeps_chr_type(monkeypatch, tmp_path, py_to_json):
    install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    c = client()
    fresh = c.get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    cached = c.get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert list(cached["CHR"]) == list(fresh["CHR"]) == ["1"]


def test_known_variants_corrupt_cache_is_ignored(monkeypatch, tmp_path, py_to_json):
    p = _v2_cache_path(str(tmp_path), "EFO_1", 5e-8, True)
    with open(p, "w") as f:
        f.write("{not json")
    fake = install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000")])])
    df = client().get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert len(fake.calls) == 1
    assert list(df["SNPID"]) == ["rs1"]


def test_known_variants_empty_retry_then_cache_empty(monkeypatch, tmp_path, py_to_json):
    # bulk returns nothing, the single-page retry also returns nothing -> empty, cached as empty
    fake = install(monkeypatch, [page("associations", []), page("associations", [])])
    c = client()
    df = c.get_known_variants_for_trait("EFO_9", cache_dir=str(tmp_path))
    assert df.empty
    assert fake.calls[1]["params"] == {"efo_id": "EFO_9", "show_child_traits": True}
    assert len(os.listdir(tmp_path)) == 1
    # the empty result is served from the cache next time
    assert c.get_known_variants_for_trait("EFO_9", cache_dir=str(tmp_path)).empty
    assert len(fake.calls) == 2


def test_known_variants_retry_first_page_succeeds(monkeypatch):
    fake = install(monkeypatch, [
        FakeResponse(None, 500),  # bulk fails
        page("associations", [assoc(1, "rs1", "A", 1e-9, "1:1000"), assoc(2, "rs2", "A", 1e-11, "1:5")]),
    ])
    df = client().get_known_variants_for_trait("Height trait", use_cache=False)
    assert fake.calls[1]["params"] == {"efo_trait": "Height trait", "show_child_traits": True}
    assert list(df["SNPID"]) == ["rs2", "rs1"]


def test_known_variants_all_above_threshold(monkeypatch, tmp_path, py_to_json):
    install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 0.01, "1:1000")])])
    df = client().get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert df.empty
    assert len(os.listdir(tmp_path)) == 1


def test_known_variants_no_usable_rows(monkeypatch, tmp_path, py_to_json):
    install(monkeypatch, [page("associations", [assoc(1, "rs1", "A", 1e-9, None)])])
    df = client().get_known_variants_for_trait("EFO_1", cache_dir=str(tmp_path))
    assert df.empty
    assert len(os.listdir(tmp_path)) == 1


def test_known_variants_no_pvalue_column_and_alt_columns(monkeypatch):
    # Rows with alternative field names: rsid / or_per_copy_num / standard_error / study_accession
    item = {"rsid": "rs7", "locations": "5:50", "standard_error": 0.1, "or_per_copy_num": 1.2,
            "trait": "X", "gene": "G", "study_accession": "GCST7", "pubmedId": "9", "author": "A"}
    install(monkeypatch, [page("associations", [item])])
    c = client()
    df = c.get_known_variants_for_trait("EFO_1", use_cache=False)
    row = df.iloc[0]
    assert (row["SNPID"], row["CHR"], row["POS"]) == ("rs7", "5", 50)
    assert row["P"] is None
    assert (row["SE"], row["OR"], row["TRAIT"], row["REPORT_GENENAME"]) == (0.1, 1.2, "X", "G")
    assert (row["STUDY"], row["PUBMEDID"], row["AUTHOR"]) == ("GCST7", "9", "A")
    assert any("No p-value column found" in r["message"] for r in c.log.records)


def test_known_variants_skips_rows_without_rsid(monkeypatch):
    install(monkeypatch, [page("associations", [
        {"snp_effect_allele": ["chr1:5-A"], "p_value": 1e-9, "locations": ["1:5"]},
        {"snp_effect_allele": ["rs8-A"], "p_value": 1e-9, "locations": [["1:9"]]},
    ])])
    c = client()
    df = c.get_known_variants_for_trait("EFO_1", use_cache=False)
    # 'chr1:5' is taken as the rsID by the split on '-'; rs8 uses a nested location list
    assert list(df["SNPID"]) == ["chr1:5", "rs8"]
    assert list(df["POS"]) == [5, 9]


def test_known_variants_mondo_falls_back_to_legacy(monkeypatch, tmp_path):
    install(monkeypatch, [page("associations", []), page("associations", [])])
    legacy_df = pd.DataFrame({"SNPID": ["rs9"], "CHR": [1], "POS": [9]})
    seen = {}

    def legacy(efo, **kw):
        seen["efo"] = efo
        seen.update(kw)
        return legacy_df

    df = client().get_known_variants_for_trait("MONDO_0005148", sig_level=1e-6, show_child_traits=False,
                                               cache_dir=str(tmp_path), legacy_fallback=legacy)
    assert df is legacy_df
    assert seen["efo"] == "MONDO_0005148"
    assert seen["source"] == "NCBI" and seen["sig_level"] == 1e-6 and seen["show_child_traits"] is False
    assert seen["cache_dir"] == str(tmp_path) and seen["use_cache"] is True


def test_known_variants_mondo_without_legacy(monkeypatch):
    install(monkeypatch, [page("associations", []), page("associations", [])])
    c = client()
    assert c.get_known_variants_for_trait("MONDO_1", use_cache=False).empty
    assert any("Fallback to old API also failed" in r["message"] for r in c.log.records)


def test_known_variants_unexpected_error_without_legacy(monkeypatch):
    c = client()

    def broken(**kw):
        raise RuntimeError("kaboom")

    monkeypatch.setattr(c, "get_associations", broken)
    assert c.get_known_variants_for_trait("EFO_1", use_cache=False).empty
    msgs = [r["message"] for r in c.log.records]
    assert any("kaboom" in m for m in msgs)
    assert any("Fallback to old API also failed" in m for m in msgs)


def test_known_variants_unexpected_error_legacy_object_with_data(monkeypatch):
    c = client()
    monkeypatch.setattr(c, "get_associations", lambda **kw: (_ for _ in ()).throw(RuntimeError("x")))

    class Legacy:
        data = pd.DataFrame({"SNPID": ["rs1"]})

    out = c.get_known_variants_for_trait("EFO_1", use_cache=False, legacy_fallback=lambda efo, **kw: Legacy())
    assert list(out["SNPID"]) == ["rs1"]
    assert out is not Legacy.data


@pytest.mark.xfail(strict=True, reason="on a v2 error the legacy_fallback result is tested with "
                                       "'if known_Sumstats and hasattr(.., \"data\")': the documented "
                                       "DataFrame return raises 'truth value is ambiguous' and is discarded")
def test_known_variants_unexpected_error_legacy_dataframe(monkeypatch):
    c = client()
    monkeypatch.setattr(c, "get_associations", lambda **kw: (_ for _ in ()).throw(RuntimeError("x")))
    legacy_df = pd.DataFrame({"SNPID": ["rs1"], "CHR": [1], "POS": [5]})
    out = c.get_known_variants_for_trait("EFO_1", use_cache=False, legacy_fallback=lambda efo, **kw: legacy_df)
    assert list(out["SNPID"]) == ["rs1"]


# ----------------------------------------------------------------------------- v1 legacy API
def test_find_v1_cache(tmp_path):
    assert _find_v1_cache("EFO_1", str(tmp_path), True) is None
    other = tmp_path / "notes_EFO_1.txt"
    other.write_text("x")
    assert _find_v1_cache("EFO_1", str(tmp_path), True) == str(other)
    sub = tmp_path / "sub"
    sub.mkdir()
    exact = sub / "GWASCatalog_EFO_1_associationsByTraitSummary_text_20240101_childTrue.json"
    exact.write_text("{}")
    assert _find_v1_cache("EFO_1", str(tmp_path), True) == str(exact)
    assert _find_v1_cache("EFO_1", str(tmp_path), False) in {str(other), str(exact)}


def test_fetch_v1_downloads_and_caches(monkeypatch, tmp_path):
    trait = {"trait": "body height", "uri": "http://www.ebi.ac.uk/efo/EFO_0004339"}
    data = {"_embedded": {"associations": [{"pvalue": 1e-9}]}}
    fake = install(monkeypatch, [trait, data])
    out = fetch_trait_associations_v1("EFO_0004339", show_child_traits=False, cache_dir=str(tmp_path),
                                      timeout=12, log=Log(verbose=False))
    assert out == data
    assert fake.calls[0]["url"] == "https://www.ebi.ac.uk/gwas/rest/api/efoTraits/EFO_0004339"
    assert fake.calls[1]["url"] == ("https://www.ebi.ac.uk/gwas/rest/api/efoTraits/EFO_0004339/associations"
                                    "?projection=associationByEfoTrait&show_child_traits=false")
    assert fake.calls[0]["timeout"] == 12 and fake.calls[0]["check"] is False
    files = os.listdir(tmp_path)
    assert len(files) == 1
    assert files[0].startswith("GWASCatalog_EFO_0004339_associationsByTraitSummary_text_")
    assert files[0].endswith("_childFalse.json")
    with open(tmp_path / files[0]) as f:
        assert json.load(f) == data
    # second call: served from the cache, no request
    again = fetch_trait_associations_v1("EFO_0004339", show_child_traits=False, cache_dir=str(tmp_path),
                                        log=Log(verbose=False))
    assert again == data
    assert len(fake.calls) == 2


def test_fetch_v1_no_cache_child_true(monkeypatch, tmp_path):
    fake = install(monkeypatch, [{"trait": "t", "uri": "u"}, {"x": 1}])
    out = fetch_trait_associations_v1("EFO_2", use_cache=False, cache_dir=str(tmp_path), log=Log(verbose=False))
    assert out == {"x": 1}
    assert fake.calls[1]["url"].endswith("show_child_traits=true")
    assert os.listdir(tmp_path)[0].endswith("_childTrue.json")


def test_fetch_v1_trait_error_status(monkeypatch, tmp_path):
    fake = install(monkeypatch, [FakeResponse(None, 404, text="nope")])
    log = Log(verbose=False)
    assert fetch_trait_associations_v1("EFO_X", use_cache=False, cache_dir=str(tmp_path), log=log) is None
    assert len(fake.calls) == 1
    assert any("nope" in r["message"] for r in log.records)


def test_fetch_v1_associations_error_status(monkeypatch, tmp_path):
    install(monkeypatch, [{"trait": "t", "uri": "u"}, FakeResponse(None, 500)])
    assert fetch_trait_associations_v1("EFO_X", use_cache=False, cache_dir=str(tmp_path),
                                       log=Log(verbose=False)) is None
    assert os.listdir(tmp_path) == []


def test_fetch_v1_network_error_raises(monkeypatch, tmp_path):
    install(monkeypatch, [NetworkError("request failed: timed out")])
    with pytest.raises(NetworkError):
        fetch_trait_associations_v1("EFO_X", use_cache=False, cache_dir=str(tmp_path), log=Log(verbose=False))


def test_fetch_v1_unwritable_cache_dir_still_returns(monkeypatch, tmp_path):
    install(monkeypatch, [{"trait": "t", "uri": "u"}, {"x": 2}])
    log = Log(verbose=False)
    missing = str(tmp_path / "does_not_exist")
    out = fetch_trait_associations_v1("EFO_X", use_cache=False, cache_dir=missing, log=log)
    assert out == {"x": 2}
    assert any("Could not save the cache" in r["message"] for r in log.records if r["level"] == "warning")
