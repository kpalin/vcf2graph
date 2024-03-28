from tempfile import NamedTemporaryFile
import pytest
import subprocess
import json

REF_FAI = "data/chm13v2.0_maskedY_rCRS.fa.fai"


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
    "vcf_file",
    ["data/example-4.1-bnd.vcf", "data/example-4.1-sv.vcf", "data/issue_49.vcf"],
)
def test_vcf_create(vcf_file):
    # Run the command and capture the output
    cmd = "python -mvcfgraph create --reference".split() + [REF_FAI]
    result = subprocess.run(cmd + ["--vcf", vcf_file], capture_output=True, text=True)

    # Check the exit code
    assert result.returncode == 0

    # Check the output

    g = json.loads(result.stdout)
    g_nodes = g["elements"]["nodes"]
    assert len(g_nodes) > 25 * 2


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
