# Acknowledgements

We acknowledge all individuals who have contributed to **WaLSAlib**, and the third parties whose work is incorporated into the library. WaLSAlib grows from collaborative scientific discussions within the [**WaLSA Team**](https://WaLSA.team/).

Please help correct omissions or inaccuracies through an [issue or pull request](https://github.com/WaLSAteam/WaLSAlib).

---

## Related Work and Support

WaLSAlib and its LineFit module are introduced in [Jafarzadeh et al. (2026), *Frontiers in Astronomy and Space Sciences*](https://doi.org/10.3389/fspas.2026.1843842). The library complements [WaLSAtools](https://WaLSA.tools/), which provides wave and oscillation analysis.

The original papers and repositories provide the author, collaboration, and funding acknowledgements for their respective methods. For bibliographic references and the software archive, see [Citation](citation.md).

---

## Independently Developed Components :material-library:

**SoFT** and **SoFTg** are developed by **Michele Berretti and upstream contributors**, and are incorporated into WaLSAlib as reviewed, pinned source snapshots. We thank their authors for making these methods available to the community.

- [SoFT — Solar Feature Tracking](https://github.com/mib-unitn/SoFT)
- [SoFTg — granule segmentation](https://github.com/mib-unitn/SoFTg)

Source attribution, runtime adaptations, and applicable terms are retained in the [third-party notices](https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md).

---

## BrightPoints observational example

We acknowledge Luke Smith, Queen’s University Belfast (QUB), for the MSc Sᴜɴʀɪꜱᴇ I example, and the Sᴜɴʀɪꜱᴇ instrument teams and funders identified in the [observational acknowledgement](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/data/ACKNOWLEDGEMENT.md). BrightPoints draws on Jafarzadeh et al. (2013), Crocker & Grier (1996), and original IDL (Interactive Data Language) routines by S. Jafarzadeh, J. C. Crocker, D. G. Grier and E. R. Weeks. See [Citation](citation.md#brightpoints).

## Python Library Dependencies :material-language-python:

WaLSAlib’s base installation uses the following scientific and supporting libraries:

- [NumPy](https://numpy.org/)
- [SciPy](https://scipy.org/)
- [ContourPy](https://contourpy.readthedocs.io/)
- [Pillow](https://pillow.readthedocs.io/)
- [Astropy](https://www.astropy.org/)
- [Matplotlib](https://matplotlib.org/)
- [pandas](https://pandas.pydata.org/)
- [scikit-image](https://scikit-image.org/)
- [pathos](https://github.com/uqfoundation/pathos)
- [fastprogress](https://github.com/fastai/fastprogress)
- [tqdm](https://tqdm.github.io/)

Optional workflows use additional libraries, including SunPy, PyEMD, IPython, PyTorch, torchvision, Lightning, OpenCV, TensorBoard, PyQt5, and WaLSAtools. See [Installation](../getting-started/installation.md) for the relevant extras and the package metadata for dependency declarations.

We are grateful to the developers of these libraries. Refer to their documentation for attribution and licensing information.

## Boundary geometry and eigenfunctions

The ConvexHull geometry and MAC routines adapt Timothy J. Duckenfield’s geometry methods with permission; the application is Duckenfield et al. (2027, in prep.). The independent Python Dirichlet solver follows the stated five-point operator and the methods of [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a) and [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b).
