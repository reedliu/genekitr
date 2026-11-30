"""Query public conversion APIs with the frozen mouse inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

from extend_hgnc_pilot import biodbnet, biomart, collect, david
from run_hgnc_pilot import read_table, web_profile


def main(output):
    queries = read_table(output / "queries.tsv")
    with ThreadPoolExecutor() as pool:
        profiles = [
            pool.submit(collect, "Ensembl_BioMart", partial(biomart, organism="mmusculus"), queries, output),
            pool.submit(collect, "bioDBnet", partial(biodbnet, taxon=10090), queries, output, batch_size=25),
            pool.submit(collect, "DAVID", partial(david, taxon=10090), queries, output, batch_size=25),
        ]
        profiles.extend(pool.submit(web_profile, name, queries, output, output,
                                    organism="mmusculus", taxon=10090,
                                    batch_size=25 if name == "mygene" else None)
                        for name in ("gconvert", "mygene"))
        for profile in profiles:
            profile.result()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
