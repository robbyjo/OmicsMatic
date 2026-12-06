"""Keep the current provider lookup consistent with the reviewed paper-tool inventory."""


def reconcile_named_coverage(inventory, registry):
    """Update both public views of named tools and leave unobserved definitions untouched."""
    by_id = {row["id"]: row for row in registry}
    names = {row["id"] for row in inventory}
    if len(by_id) != len(registry) or len(names) != len(inventory):
        raise ValueError("Repeated provider or inventory ID")
    missing = names.difference(by_id)
    if missing:
        raise ValueError("Named tools lack provider definitions: " + ", ".join(sorted(missing)))

    fields = (("current_coverage", "implementation_status"),
              ("existing_source", "implementation_source"),
              ("coverage_note", "implementation_scope"))
    changes = {key: 0 for key, _ in fields}
    for item in inventory:
        definition = by_id[item["id"]]
        for key, canonical in fields:
            value = item[canonical]
            if definition[key] != value:
                changes[key] += 1
            for view in (definition, item):
                previous = view[key]
                if previous == value:
                    continue
                if key == "coverage_note" and previous:
                    history = view.setdefault("superseded_coverage_notes", [])
                    if previous not in history:
                        history.append(previous)
                view[key] = value
    return {"named_tools_checked": len(names),
            "additional_provider_definitions_preserved": len(by_id) - len(names),
            "provider_fields_corrected": changes}
