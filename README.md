# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/PyFiberModes/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                           |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| PyFiberModes/analysis.py       |      149 |        8 |       78 |        6 |     92.95% |229-\>231, 240-\>244, 245, 252-\>270, 293-294, 305-307, 361, 364 |
| PyFiberModes/experiment.py     |      100 |       14 |       44 |       13 |     79.86% |52, 64, 68, 76-\>71, 137-138, 186, 188, 192, 194, 196, 218, 220, 237-238 |
| PyFiberModes/fiber.py          |      303 |       38 |       50 |        9 |     86.69% |28, 33, 56, 73, 78, 83, 127, 153, 159-160, 166-167, 195, 205, 215, 235, 245, 249, 260-262, 303, 350, 357, 381-382, 387-388, 392, 438, 475, 477, 566, 581, 589-591, 600, 604 |
| PyFiberModes/field.py          |      178 |       10 |       40 |        9 |     91.28% |32, 122, 215, 216-\>218, 219, 221-\>224, 259, 304-305, 312, 315, 353 |
| PyFiberModes/loader.py         |       57 |        5 |       16 |        3 |     89.04% |47, 85, 191-193 |
| PyFiberModes/materials.py      |       51 |        4 |        6 |        1 |     91.23% | 84, 92-94 |
| PyFiberModes/models.py         |       24 |        3 |        8 |        3 |     81.25% |31, 35, 64 |
| PyFiberModes/optimization.py   |      154 |       18 |       54 |       15 |     84.13% |151, 154, 164, 168, 179, 202, 272, 293, 308, 317-318, 369, 372, 377, 398-399, 424, 429 |
| PyFiberModes/profiles.py       |       33 |        3 |        6 |        3 |     84.62% |36, 70, 72 |
| PyFiberModes/propagation.py    |      175 |        9 |       64 |        8 |     92.89% |33, 65-66, 86, 238, 336, 362, 385, 411 |
| PyFiberModes/resonances.py     |       36 |        4 |       10 |        4 |     82.61% |65, 67, 77, 146 |
| PyFiberModes/sensitivity.py    |       25 |        2 |        6 |        2 |     87.10% |    43, 85 |
| PyFiberModes/solver/results.py |       27 |        4 |        8 |        1 |     80.00% | 42, 51-53 |
| PyFiberModes/source.py         |       24 |        2 |        0 |        0 |     91.67% |    81, 92 |
| PyFiberModes/studio.py         |      205 |       63 |       82 |        7 |     68.64% |54, 120, 125-134, 137, 225, 236, 242-309, 313 |
| **TOTAL**                      | **1670** |  **187** |  **486** |   **84** | **86.22%** |           |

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