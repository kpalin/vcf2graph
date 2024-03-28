from tempfile import NamedTemporaryFile
import pytest
import subprocess
import json


REF_FAI = "data/chm13v2.0_maskedY_rCRS.fa.fai"

TINY_FAI = "data/tiny.fai"


def test_command_line():
    # Run the command and capture the output
    cmd = "python -mvcfgraph create --reference".split() + [REF_FAI]
    result = subprocess.run(cmd, capture_output=True, text=True)

    # Check the exit code
    assert result.returncode == 0

    # Check the output

    g = json.loads(result.stdout)
    g_nodes = g["elements"]["nodes"]
    assert len(g_nodes) == 25 * 2


def test_command_line():
    # Run the command and capture the output
    cmd = "python -mvcfgraph create --reference".split() + [REF_FAI]
    result = subprocess.run(cmd, capture_output=True, text=True)

    # Check the exit code
    assert result.returncode == 0

    # Check the output

    g = json.loads(result.stdout)
    g_nodes = g["elements"]["nodes"]
    assert len(g_nodes) == 25 * 2


def test_command_line():
    # Run the command and capture the output
    cmd = "python -mvcfgraph create --reference data/chm13v2.0_maskedY_rCRS.fa.fai".split()
    result = subprocess.run(cmd, capture_output=True, text=True)

    # Check the exit code
    assert result.returncode == 0

    # Check the output

    g = json.loads(result.stdout)
    g_nodes = g["elements"]["nodes"]
    assert len(g_nodes) == 25 * 2


@pytest.mark.parametrize(
    "vcf_file,ref_fai",
    [
        ("data/example-4.1-bnd.vcf", TINY_FAI),
        ("data/example-4.1-sv.vcf", REF_FAI),
        ("data/del.vcf", REF_FAI),
        ("data/issue_49.vcf", REF_FAI),
        ("data/tra.vcf", TINY_FAI),
        ("data/tra_same.vcf", TINY_FAI),
        ("data/mate.vcf", TINY_FAI),
        ("data/dbl_bnd.vcf", TINY_FAI),
        ("data/inv.vcf", TINY_FAI),
    ],
)
def test_vcf_create(vcf_file, ref_fai):
    import vcfgraph

    # Run the command and capture the output
    vcfgraph.main(
        [
            "create",
            "--reference",
            ref_fai,
            "--vcf",
            vcf_file,
            "--dot",
            vcf_file + ".png",
        ]
    )
    assert True


def test_roundtrip():
    from vcfgraph.bpgraph import BreakpointGraph

    with NamedTemporaryFile(suffix=".json", mode="+tw") as tmpf:
        g = BreakpointGraph(fai=REF_FAI)
        import json

        d = g.cytoscape_data()
        json.dump(d, tmpf)
        tmpf.flush()
        gload = BreakpointGraph(injson=tmpf.name)

    assert len(g.G.nodes) == 25 * 2
    assert len(g.G.nodes) == len(gload.G.nodes)
    assert len(g.G.edges) == len(gload.G.edges)

    for n in g.G.nodes:
        assert n in gload.G.nodes
    for e in g.G.edges:
        assert e in gload.G.edges


def test_break_adds():
    from vcfgraph.bpgraph import BreakpointGraph

    g = BreakpointGraph(fai=TINY_FAI)
    l, r = g.get_break_at("chr1", 100)
    l2, r2 = g.get_break_at("chr2", 200)

    l_check, r_check = g.get_break_at("chr1", 100)
    l_check2, r_check2 = g.get_break_at("chr2", 200)
    assert l_check == l
    assert r_check == r

    assert l_check2 == l2
    assert r_check2 == r2

    assert g.validate()


def test_ligations():
    from vcfgraph.bpgraph import BreakpointGraph

    g = BreakpointGraph(fai=TINY_FAI)
    l, r = g.get_break_at("chr1", 100)
    l2, r2 = g.get_break_at("chr2", 200)

    l_check, r_check = g.get_break_at("chr1", 100)
    l_check2, r_check2 = g.get_break_at("chr2", 200)
    assert l_check == l
    assert r_check == r

    assert l_check2 == l2
    assert r_check2 == r2

    g.add_ligation(l, r2)

    assert g.validate()

    l, r = g.find_seq_edge("chr1", 1)
    assert l == "chr1:1p"
    assert r == "chr1:100q"

    l, r = g.find_seq_edge("chr1", 100)
    assert l == "chr1:1p"
    assert r == "chr1:100q"

    l, r = g.find_seq_edge("chr1", 101)
    assert l == "chr1:101p"
    assert r == "chr1:1000q"
