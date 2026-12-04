"""End-to-end tests for cnetmcmc, the Bayesian sampler.

cnetmcmc is the least mature of the three tools, so these tests stay at the
level of "it runs and writes traces of the right shape". They use
tests/data/mcmc-ci.cfg, which is config/cnet_mcmc.cfg with the chain shortened
from 2000 draws to 50 so the suite stays quick.
"""

from __future__ import annotations

import re
from itertools import groupby

import pytest

from helpers import cli
from helpers.outputs import (is_balanced_newick, read_copy_numbers, read_mcmc_params,
                             read_mcmc_trees)

from conftest import Simulation

# From tests/data/mcmc-ci.cfg: 50 draws, 10 burn-in, sampling every 5th.
N_DRAWS = 50
N_BURNIN = 10
N_GAP = 5

EXPECTED_LEAVES = cli.NS + 1


@pytest.fixture(scope="module")
def mcmc_run(tmp_path_factory, data_dir, tiny_sim: Simulation, cnetmcmc, run):
    """Run one chain and share it across the tests in this module."""
    outdir = tmp_path_factory.mktemp("mcmc")
    trace_param = outdir / "chain.p"
    trace_tree = outdir / "chain.t"

    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            # haplotype-specific input; cli.cnetmcmc_args passes --is_total 0
            cn_file=tiny_sim.haplotype_cn,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=trace_param,
            trace_tree=trace_tree,
        ),
    ]).assert_ok()

    return result, trace_param, trace_tree


def test_writes_both_trace_files(mcmc_run):
    _, trace_param, trace_tree = mcmc_run

    assert trace_param.is_file(), "no parameter trace written"
    assert trace_tree.is_file(), "no tree trace written"


def test_same_seed_gives_the_same_traces(mcmc_run, tmp_path, data_dir,
                                         tiny_sim: Simulation, cnetmcmc, run):
    """A chain is a random walk, so the seed is the only thing that makes it
    repeatable. Compares the traces byte for byte with the shared run."""
    _, trace_param, trace_tree = mcmc_run
    again_param = tmp_path / "again.p"
    again_tree = tmp_path / "again.t"

    run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.haplotype_cn,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=again_param,
            trace_tree=again_tree,
        ),
    ]).assert_ok()

    assert again_param.read_bytes() == trace_param.read_bytes(), (
        "same seed, different parameter trace"
    )
    assert again_tree.read_bytes() == trace_tree.read_bytes(), (
        "same seed, different tree trace"
    )


def test_parameter_trace_has_the_expected_number_of_samples(mcmc_run):
    _, trace_param, _ = mcmc_run

    header, samples = read_mcmc_params(trace_param)

    assert header[0] == "state"
    assert "lnl" in header

    # Post-burn-in draws, thinned by n_gap.
    expected = (N_DRAWS - N_BURNIN) // N_GAP
    assert len(samples) == expected, (
        f"expected {expected} post-burn-in samples, got {len(samples)}"
    )


def test_sampled_log_likelihoods_are_finite(mcmc_run):
    _, trace_param, _ = mcmc_run

    header, samples = read_mcmc_params(trace_param)
    lnl_index = header.index("lnl")

    for row in samples:
        value = row[lnl_index]
        assert value == value, "NaN log-likelihood in the trace"
        assert value < 0, f"log-likelihood should be negative, got {value}"


def test_sampled_states_advance_monotonically(mcmc_run):
    _, trace_param, _ = mcmc_run

    _, samples = read_mcmc_params(trace_param)
    states = [row[0] for row in samples]

    assert states == sorted(states), "MCMC state numbers are not increasing"
    assert states[0] >= N_BURNIN, "burn-in samples leaked into the trace"


def test_tree_trace_contains_valid_newick(mcmc_run):
    _, _, trace_tree = mcmc_run

    trees = read_mcmc_trees(trace_tree)
    assert trees, "no trees found in the tree trace"

    for newick in trees:
        assert is_balanced_newick(newick), f"malformed Newick: {newick}"
        # Every leaf appears exactly once, so the commas separating them
        # number one fewer than the leaves.
        assert newick.count(",") == EXPECTED_LEAVES - 1, (
            f"expected {EXPECTED_LEAVES} leaves in {newick}"
        )


def test_shipped_config_loads_and_the_command_line_overrides_it(
    tmp_path, repo_root, tiny_sim: Simulation, cnetmcmc, run
):
    """config/cnet_mcmc.cfg must stay loadable by the current cnetmcmc.

    cnetmcmc rejects unknown keys, so a renamed or removed option would break
    every default run of bin/run-cnetmcmc.sh. The chain is cut short on the
    command line, which takes precedence over the config file -- the sample
    count shows which one won.
    """
    trace_param = tmp_path / "chain.p"
    n_draws, n_burnin, n_gap = 20, 10, 5    # the file says 2000, 1000, 10

    run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.haplotype_cn,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=repo_root / "config" / "cnet_mcmc.cfg",
            trace_param=trace_param,
            trace_tree=tmp_path / "chain.t",
            **{"--n_draws": n_draws, "--n_burnin": n_burnin, "--n_gap": n_gap},
        ),
    ]).assert_ok()

    _, samples = read_mcmc_params(trace_param)
    assert len(samples) == (n_draws - n_burnin) // n_gap, (
        "the command-line chain length did not override the config file"
    )


def test_total_copy_numbers_are_read_with_is_total_1(tmp_path, data_dir,
                                                     tiny_sim: Simulation,
                                                     cnetmcmc, run):
    """model=2 also takes total copy numbers: the four-column file with
    --is_total 1 runs a chain.

    cnetmcmc used to hand its input options to the reader in the wrong
    fields, so is_total took the value of incl_all (0 in mcmc-ci.cfg) and
    this file was rejected for having four columns, not five.
    """
    trace_param = tmp_path / "chain.p"
    run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.cn,          # total CN: four columns
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=trace_param,
            trace_tree=tmp_path / "chain.t",
            **{"--is_total": 1},
        ),
    ]).assert_ok()

    assert trace_param.is_file(), "no parameter trace written"


@pytest.mark.parametrize("incl_all", [0, 1])
def test_incl_all_decides_which_sites_are_kept(tmp_path, data_dir,
                                               tiny_sim: Simulation,
                                               cnetmcmc, run, incl_all):
    """With --is_bin 0, incl_all 1 keeps every input site and incl_all 0 only
    the sites that are not normal (total copy number 2) in every sample.

    cnetmcmc used to read incl_all as 0 whatever it was given: with total
    copy numbers and incl_all 1 it kept 7 of the 50 sites of this file.
    """
    normal: dict[tuple[int, int], bool] = {}
    for _, chrom, site, cn in read_copy_numbers(tiny_sim.cn).rows:
        normal[(chrom, site)] = normal.get((chrom, site), True) and cn == 2
    n_all = len(normal)
    n_variable = sum(1 for is_normal in normal.values() if not is_normal)
    assert 0 < n_variable < n_all, "the test data needs normal and changed sites"

    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.cn,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
            **{"--is_total": 1, "--is_bin": 0, "--incl_all": incl_all},
        ),
    ]).assert_ok()

    kept = re.search(r"Total number of segments:\s+(\d+)", result.stdout)
    assert kept, "no site count in the output:\n" + str(result)
    expected = n_all if incl_all else n_variable
    assert int(kept.group(1)) == expected, (
        f"incl_all {incl_all}: kept {kept.group(1)} sites, expected {expected}"
    )


@pytest.mark.parametrize("is_bin", [0, 1])
def test_is_bin_decides_whether_adjacent_sites_are_merged(
    tmp_path, data_dir, cnetmcmc, run, is_bin
):
    """Duplicate fixture sites so ignoring --is_bin changes the site count."""
    cn_file = tmp_path / "duplicated-cn.txt"
    with cn_file.open("w") as out:
        for sample, chrom, site, cn in read_copy_numbers(data_dir / "tiny-cn.txt.gz").rows:
            for duplicate in (2 * site - 1, 2 * site):
                out.write(f"{sample}\t{chrom}\t{duplicate}\t{cn}\n")

    profiles: dict[tuple[int, int], list[int]] = {}
    for sample, chrom, site, cn in read_copy_numbers(cn_file).rows:
        if sample <= cli.NS:  # the reader skips the extra normal sample
            profiles.setdefault((chrom, site), []).append(cn)
    patterns = [(chrom, tuple(cns)) for (chrom, _), cns in sorted(profiles.items())]
    normal = (2,) * cli.NS
    n_variable = sum(cns != normal for _, cns in patterns)
    # Group before dropping invariant sites: they separate variable runs.
    # Including the chromosome prevents merging across chromosome boundaries.
    n_merged = sum(cns != normal for (_, cns), _ in groupby(patterns))
    assert 0 < n_merged < n_variable < len(patterns), (
        "the fixture needs invariant sites and adjacent identical variable sites"
    )

    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=cn_file,
            times_file=data_dir / "tiny-rel-times.txt",
            tree_file=data_dir / "tiny-tree.txt",
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
            **{"--is_total": 1, "--is_bin": is_bin, "--incl_all": 1},
        ),
    ]).assert_ok()

    kept = re.search(
        r"(?:Total number of segments|Found segments "
        r"\(after merging consecutive bins\)):\s+(\d+)",
        result.stdout,
    )
    assert kept, "no site count in the output:\n" + str(result)
    expected = n_merged if is_bin else len(patterns)
    assert int(kept.group(1)) == expected, (
        f"is_bin {is_bin}: kept {kept.group(1)} sites, expected {expected}"
    )


def test_a_file_that_does_not_match_is_total_is_rejected(tmp_path, data_dir,
                                                        tiny_sim: Simulation,
                                                        cnetmcmc, run):
    """--is_total 0 needs the five-column haplotype-specific file; the
    four-column total file must not be silently accepted."""
    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.cn,          # four columns, with --is_total 0
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
        ),
    ])

    combined = result.stdout + result.stderr
    assert "5 columns" in combined, (
        "expected a column-count complaint, got:\n" + str(result)
    )
    assert not (tmp_path / "chain.p").exists(), (
        "cnetmcmc wrote a trace despite rejecting the input"
    )


def test_rejected_input_exits_non_zero(tmp_path, data_dir, tiny_sim: Simulation,
                                       cnetmcmc, run):
    """A fatal input error must be visible to the caller as a non-zero status.

    This is what lets a shell script, CI job, or Nextflow process notice that
    a chain never ran.
    """
    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.cn,          # four columns, with --is_total 0
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
        ),
    ])

    assert result.returncode != 0


def test_missing_input_file_is_rejected_with_a_message(tmp_path, data_dir,
                                                       tiny_sim: Simulation,
                                                       cnetmcmc, run):
    """A missing copy-number file used to segfault after printing "0 bins".
    A crash is also non-zero, so require a positive exit code (a signal
    gives a negative one) and a message naming the file."""
    missing = tmp_path / "no-such-file-haplotype-cn.txt.gz"
    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=missing,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=data_dir / "mcmc-ci.cfg",
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
        ),
    ])

    assert result.returncode > 0, (
        f"expected a clean non-zero exit, got {result.returncode}\n{result}"
    )
    assert str(missing) in result.stdout + result.stderr, str(result)


def test_missing_config_file_is_rejected_with_a_message(tmp_path, data_dir,
                                                        tiny_sim: Simulation,
                                                        cnetmcmc, run):
    """A config file that does not exist used to be parsed as empty, so a
    wrong path silently ran the chain with the built-in defaults."""
    missing = tmp_path / "no-such.cfg"
    result = run([
        cnetmcmc,
        *cli.cnetmcmc_args(
            cn_file=tiny_sim.haplotype_cn,
            times_file=tiny_sim.times,
            tree_file=tiny_sim.tree,
            config_file=missing,
            trace_param=tmp_path / "chain.p",
            trace_tree=tmp_path / "chain.t",
        ),
    ])

    assert result.returncode > 0, str(result)
    assert str(missing) in result.stdout + result.stderr, str(result)
    assert not (tmp_path / "chain.p").exists(), (
        "cnetmcmc ran a chain despite the missing config file"
    )
