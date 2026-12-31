"""支持以 python -m conifer 的方式运行命令行。"""

import sys

from .cli import main

sys.exit(main())
