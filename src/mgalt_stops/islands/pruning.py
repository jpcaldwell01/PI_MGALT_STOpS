"""Pruning of the launch window and the times of flight to where the members gather."""
import logging

import numpy as np
from sklearn.cluster import DBSCAN

from mgalt_stops.ephemeris.dates import from_jd

log = logging.getLogger(__name__)

RADIUS = 7.5            # members this close are neighbours [days]
NEIGHBOURS = 10         # that make a member the core of a cluster
SMALLEST_SHARE = 0.1    # of all members, for a cluster to count


def prune_to_clusters(problem, dates):
    """Limit the dates to the box around all large clusters. Without one, nothing changes.

    ``dates`` has a row for each member: departure date, times of flight, and flyby dates,
    which are ignored.
    """
    space = problem.space
    columns = space.layout.dates[: problem.setup.legs + 1]
    dates = dates[:, : len(columns)]
    labels = DBSCAN(eps=RADIUS, min_samples=NEIGHBOURS, n_jobs=-1).fit(dates).labels_
    clusters = [label for label in np.unique(labels)
                if label != -1 and np.sum(labels == label) >= SMALLEST_SHARE * len(dates)]
    problem.clusters_found = bool(clusters)
    if not clusters:
        log.info("Cluster pruning found no clusters.")
        return
    inside = dates[np.isin(labels, clusters)]
    space.pruned_low[columns] = inside.min(axis=0)
    space.pruned_high[columns] = inside.max(axis=0)
    log.info("Cluster pruning found %d cluster(s): departure %s, times of flight %s", len(clusters),
             " to ".join(str(from_jd(jd).date()) for jd in (inside[:, 0].min(), inside[:, 0].max())),
             ", ".join(f"{column.min():.2f} to {column.max():.2f} days" for column in inside[:, 1:].T))
