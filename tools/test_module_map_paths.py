#!/usr/bin/env python3
# Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT
"""Exercise Windows and POSIX repository paths on every CI operating system."""
from pathlib import PurePosixPath, PureWindowsPath
import unittest

from module_map import relative


class RepositoryPaths(unittest.TestCase):
    """Native separators must never leak into include names or Markdown URLs."""

    def test_host_independent_annotations_and_links(self):
        for path_type, root in ((PurePosixPath, '/checkout/project'),
                                (PureWindowsPath, r'D:\a\project\project')):
            base = path_type(root)
            for name in ('src/signal_baseline.c', 'include/itauba/analysis.h',
                         'include/curupixa/global/lowlevel.h', 'src/space name.c'):
                with self.subTest(host=path_type.__name__, name=name):
                    self.assertEqual(relative(base / name, base), name)
            include = relative(base / 'include/itauba/analysis.h', base / 'include')
            self.assertEqual('<' + include + '>', '<itauba/analysis.h>')
            source = relative(base / 'src/signal_baseline.c', base)
            self.assertEqual(f'[{source}](../{source})',
                             '[src/signal_baseline.c](../src/signal_baseline.c)')


if __name__ == '__main__':
    unittest.main()
