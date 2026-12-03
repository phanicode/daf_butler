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
from __future__ import annotations

__all__ = ("queryCalibValidity",)

import math
from collections.abc import Iterable

from astropy.table import Table
from astropy.time import Time

from .._butler import Butler
from .._collection_type import CollectionType
from .._timespan import Timespan


def queryCalibValidity(
    repo: str,
    glob: Iterable[str],
    collections: Iterable[str],
    begin_date: str | None = None,
    end_date: str | None = None,
    show_uri: bool = False,
) -> list[Table]:
    """Get the validity ranges of certified calibrations.

    Parameters
    ----------
    repo : `str`
        URI to the location of the repo or URI to a config file describing the
        repo and its location.
    glob : `~collections.abc.Iterable` [`str`]
        Glob-style expressions that identify the dataset types to report.
        If empty, all dataset types in the calibration collections are
        reported.
    collections : `~collections.abc.Iterable` [`str`]
        Expressions that identify the collections to search. Chained
        collections are flattened and only `~CollectionType.CALIBRATION`
        collections are searched.
    begin_date : `str`, optional
        Only report validity ranges overlapping a window that starts at this
        ISO-8601 TAI time. Unbounded if not given.
    end_date : `str`, optional
        Only report validity ranges overlapping a window that ends
        (exclusive) at this ISO-8601 TAI time. Unbounded if not given.
    show_uri : `bool`, optional
        Include the URI of each dataset.

    Returns
    -------
    tables : `list` [`astropy.table.Table`]
        One table per dataset type, sorted by data ID and validity start.
    """
    window = None
    if begin_date is not None or end_date is not None:
        window = Timespan(
            Time(begin_date, scale="tai") if begin_date is not None else None,
            Time(end_date, scale="tai") if end_date is not None else None,
        )
    with Butler.from_config(repo, writeable=False, without_datastore=not show_uri) as butler:
        infos = butler.collections.query_info(
            collections,
            collection_types={CollectionType.CALIBRATION},
            flatten_chains=True,
            include_summary=True,
        )
        calibs = [info.name for info in infos]
        summary_types = set().union(*(info.dataset_types for info in infos))
        dataset_types = [
            dataset_type
            for dataset_type in butler.registry.queryDatasetTypes(glob or ...)
            if dataset_type.name in summary_types
        ]
        tables = []
        for dataset_type in sorted(dataset_types, key=lambda dt: dt.name):
            name = dataset_type.name
            with butler.query() as query:
                query = query.join_dataset_search(dataset_type, calibs)
                if window is not None:
                    query = query.where(f"{name}.timespan OVERLAPS window", bind={"window": window})
                results = query.general(
                    dataset_type.dimensions,
                    dataset_fields={name: {"dataset_id", "run", "collection", "timespan"}},
                    find_first=False,
                )
                found_rows = [
                    (data_id, refs[0], row[f"{name}.timespan"], row[f"{name}.collection"])
                    for data_id, refs, row in results.iter_tuples(dataset_type)
                ]
            if not found_rows:
                continue
            found_rows.sort(key=lambda r: (r[0], -math.inf if r[2].begin is None else r[2].begin.mjd))
            tables.append(
                Table(
                    rows=[
                        {
                            "type": name,
                            **data_id.required,
                            "begin": "-inf" if timespan.begin is None else timespan.begin.isot,
                            "end": "inf" if timespan.end is None else timespan.end.isot,
                            "run": ref.run,
                            "collection": collection,
                            **({"URI": str(butler.getURI(ref))} if show_uri else {}),
                        }
                        for data_id, ref, timespan, collection in found_rows
                    ]
                )
            )
        return tables
