"""Identity-based lookup for Figure 2 cohort summaries."""
def cohort_summary(summary, project):
    rows = summary.loc[summary['project'] == project]
    if len(rows) != 1:
        raise ValueError(f"Expected one summary for {project}; found {len(rows)}")
    return rows.iloc[0].to_dict()
