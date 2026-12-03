# This file is part of daf_butler.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (http://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This software is dual licensed under the GNU General Public License and also
# under a 3-clause BSD license. Recipients may choose which of these licenses
# to use; please see the files gpl-3.0.txt and/or bsd_license.txt,
# respectively.  If you choose the GPL option then the following text applies
# (but note that there is still no warranty even if you opt for BSD instead):
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

"""Unit tests for daf_butler CLI query-calib-validity command."""

import os
import unittest

import astropy.time

from lsst.daf.butler import Butler, CollectionType, Timespan
from lsst.daf.butler.cli.cmd import query_calib_validity
from lsst.daf.butler.script import queryCalibValidity
from lsst.daf.butler.tests import CliCmdTestBase, DatastoreMock
from lsst.daf.butler.tests.utils import makeTestTempDir, removeTestTempDir

TESTDIR = os.path.abspath(os.path.dirname(__file__))


class QueryCalibValidityCmdTest(CliCmdTestBase, unittest.TestCase):
    """Test the query-calib-validity command line."""

    mockFuncName = "lsst.daf.butler.cli.cmd.commands.script.queryCalibValidity"

    @staticmethod
    def defaultExpected():
        return dict(repo=None, glob=(), collections=(), begin_date=None, end_date=None, show_uri=False)

    @staticmethod
    def command():
        return query_calib_validity

    def test_minimal(self):
        """Test only required parameters."""
        self.run_test(
            ["query-calib-validity", "here", "--collections", "calib"],
            self.makeExpected(repo="here", collections=("calib",)),
        )

    def test_requiredMissing(self):
        """Test that --collections is required."""
        self.run_missing(["query-calib-validity", "here"], r"Missing option ['\"]--collections['\"]")

    def test_all(self):
        """Test all parameters."""
        self.run_test(
            [
                "query-calib-validity",
                "here",
                "bias*",
                "--collections",
                "a,b",
                "--begin-date",
                "2020-01-01",
                "--end-date",
                "2020-02-01",
                "--show-uri",
            ],
            self.makeExpected(
                repo="here",
                glob=("bias*",),
                collections=("a", "b"),
                begin_date="2020-01-01",
                end_date="2020-02-01",
                show_uri=True,
            ),
        )


class QueryCalibValidityScriptTest(unittest.TestCase):
    """Test the query-calib-validity script interface."""

    def setUp(self):
        self.root = makeTestTempDir(TESTDIR)
        Butler.makeRepo(self.root)
        with Butler.from_config(self.root, writeable=True) as butler:
            DatastoreMock.apply(butler)
            butler.import_(filename="resource://lsst.daf.butler/tests/registry_data/base.yaml")
            butler.import_(filename="resource://lsst.daf.butler/tests/registry_data/datasets.yaml")
            butler.collections.register("calib", CollectionType.CALIBRATION)
            butler.collections.register("chain", CollectionType.CHAINED)
            butler.collections.redefine_chain("chain", ["calib", "imported_g"])
            t1 = astropy.time.Time("2020-01-01T01:00:00", scale="tai")
            t2 = astropy.time.Time("2020-01-01T02:00:00", scale="tai")
            bias2a = butler.find_dataset("bias", instrument="Cam1", detector=2, collections="imported_g")
            bias2b = butler.find_dataset("bias", instrument="Cam1", detector=2, collections="imported_r")
            bias3a = butler.find_dataset("bias", instrument="Cam1", detector=3, collections="imported_g")
            butler.registry.certify("calib", [bias2b], Timespan(t2, None))
            butler.registry.certify("calib", [bias2a, bias3a], Timespan(t1, t2))

    def tearDown(self):
        removeTestTempDir(self.root)

    def testQuery(self):
        (table,) = queryCalibValidity(self.root, glob=(), collections=("chain",))
        self.assertEqual(list(table["detector"]), [2, 2, 3])
        self.assertEqual(list(table["run"]), ["imported_g", "imported_r", "imported_g"])
        self.assertEqual(
            list(table["begin"]),
            ["2020-01-01T01:00:00.000000", "2020-01-01T02:00:00.000000", "2020-01-01T01:00:00.000000"],
        )
        self.assertEqual(
            list(table["end"]), ["2020-01-01T02:00:00.000000", "inf", "2020-01-01T02:00:00.000000"]
        )

    def testWindow(self):
        (table,) = queryCalibValidity(
            self.root, glob=("b*",), collections=("calib",), begin_date="2020-01-01T03:00:00"
        )
        self.assertEqual(list(table["run"]), ["imported_r"])
        self.assertEqual(
            queryCalibValidity(self.root, glob=(), collections=("calib",), end_date="2020-01-01T01:00:00"),
            [],
        )
        self.assertEqual(queryCalibValidity(self.root, glob=("flat",), collections=("calib",)), [])


if __name__ == "__main__":
    unittest.main()
