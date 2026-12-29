# bfss-bootstrap

Code accompanying a paper on bootstrapping the BFSS matrix model.

- `infinite-n/bfss/`: the bootstrap at infinite N.
- `infinite-n/level13/`: the results of level 13, and the proof of a bound at level 13.
- `infinite-n/o2/`: the bootstrap at infinite N of the model with two supercharges.
- [Upper-edge report](infinite-n/upper-edge/upper-edge.pdf) and [verification files](infinite-n/upper-edge/upper-edge-verification.zip) for the large-radius bound on K. To check the proof, unzip the archive and follow the enclosed README.
- `finite-n/`: the bootstrap of the SU(2), SU(3) and SU(4) models.
- [BFSS Bootstrap](docs/): the interactive companion to the paper. Open `docs/index.html` in a browser to view it locally.

## License

- The code is under the BSD 3-Clause license, see `LICENSE`.
- `finite-n/su3_bfss/solver/` is an exception. It has changes to [sdpa-dd-omp](https://github.com/Canonical111/sdpa-dd-omp), a version of
  SDPA-DD, and is under the GNU General Public License, version 2 or later. See `COPYING` in that folder.
- The text and the results are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), see `LICENSE-CC-BY-4.0.txt`: the report in
  `infinite-n/upper-edge/`, the text and figures of the website in `docs/`, and the data files with results and certificates in `finite-n/`
  and `infinite-n/`. If you use them, please cite the paper.
- The fonts and KaTeX in `docs/` have their own licenses, in `docs/fonts/`.
