import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(__file__))


@pytest.fixture(scope="session")
def scroll(tmp_path_factory):
    from made_up import write_scroll

    return write_scroll(str(tmp_path_factory.mktemp("scroll")))
