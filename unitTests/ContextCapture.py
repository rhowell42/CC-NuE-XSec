import ctypes
import os
import sys
import tempfile
from contextlib import contextmanager


# Context manager to capture C-level stdout and stderr output. This is useful for testing code that writes directly to the C-level file descriptors, bypassing Python's sys.stdout and sys.stderr.
@contextmanager
def capture_c_output():
    libc = ctypes.CDLL(None)

    def flush_all():
        sys.stdout.flush()
        sys.stderr.flush()
        libc.fflush(None)

    flush_all()

    orig_stdout_fd = os.dup(1)
    orig_stderr_fd = os.dup(2)

    with tempfile.TemporaryFile(mode="w+b") as tmp:
        try:
            os.dup2(tmp.fileno(), 1)
            os.dup2(tmp.fileno(), 2)
            yield tmp
        finally:
            flush_all()
            os.dup2(orig_stdout_fd, 1)
            os.dup2(orig_stderr_fd, 2)
            os.close(orig_stdout_fd)
            os.close(orig_stderr_fd)
