# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                           |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| PyFiberModes/analysis.py       |      149 |        8 |       78 |        6 |     92.95% |229-\>231, 240-\>244, 245, 252-\>270, 293-294, 305-307, 361, 364 |
| PyFiberModes/coordinates.py    |       63 |        7 |        6 |        1 |     85.51% |32, 59, 64, 70, 76-78 |
| PyFiberModes/experiment.py     |       99 |       13 |       44 |       12 |     81.12% |52, 64, 68, 76-\>71, 137-138, 186, 189, 191, 193, 215, 217, 234-235 |
| PyFiberModes/fiber.py          |      304 |       40 |       54 |       11 |     85.75% |39, 44, 56, 69, 82, 88, 93, 98, 139, 167, 173-174, 180-181, 209, 219, 229, 249, 259, 263, 274-276, 316, 363, 370, 394-395, 400-401, 405, 451, 488, 490, 580, 595, 603-605, 614, 618 |
| PyFiberModes/field.py          |      143 |        7 |       24 |        8 |     91.02% |32, 35, 121, 214, 215-\>217, 218, 220-\>223, 258, 272 |
| PyFiberModes/loader.py         |       56 |        5 |       16 |        3 |     88.89% |47, 84, 190-192 |
| PyFiberModes/materials.py      |       64 |       10 |       18 |        7 |     79.27% |31, 37, 49, 63, 96, 104-106, 114, 119 |
| PyFiberModes/models.py         |       26 |        3 |       10 |        3 |     83.33% |31, 37, 66 |
| PyFiberModes/optimization.py   |      155 |       19 |       56 |       16 |     83.41% |151, 154, 164, 168, 179, 202, 272, 293, 305, 314-315, 355, 367, 370, 375, 395-396, 421, 426 |
| PyFiberModes/plotting.py       |       40 |        7 |       18 |        5 |     79.31% |52-53, 59, 67, 89, 91, 93 |
| PyFiberModes/profiles.py       |       35 |        4 |        8 |        4 |     81.40% |36, 70, 72, 77 |
| PyFiberModes/propagation.py    |      128 |        8 |       52 |        7 |     91.67% |23, 55-56, 76, 221, 247, 270, 296 |
| PyFiberModes/resonances.py     |       29 |        4 |        8 |        4 |     78.38% |65, 67, 82, 149 |
| PyFiberModes/sensitivity.py    |       25 |        2 |        6 |        2 |     87.10% |    43, 85 |
| PyFiberModes/solver/results.py |       27 |        4 |        8 |        1 |     80.00% | 42, 51-53 |
| PyFiberModes/source.py         |       30 |        6 |        4 |        1 |     73.53% |26, 38-40, 87, 98 |
| PyFiberModes/studio.py         |      205 |       63 |       82 |        7 |     68.64% |54, 120, 125-134, 137, 225, 236, 242-309, 313 |
| **TOTAL**                      | **1710** |  **210** |  **506** |   **98** | **84.75%** |           |

5 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/MartinPdeS/PyFiberModes/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FPyFiberModes%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.