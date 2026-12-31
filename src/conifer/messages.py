"""日志输出。

所有信息写入标准错误，保证标准输出不被污染，便于管道传递。
"""

import sys


def log(tag, message):
    """输出一条带阶段标签的日志。tag 取值：初始化、运行、警告、错误、完成。"""
    print(f"[{tag}] {message}", file=sys.stderr, flush=True)


def info(message):
    log("运行", message)


def warn(message):
    log("警告", message)
