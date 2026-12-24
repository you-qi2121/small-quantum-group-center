"""Page names shared by the atlas generator, publisher and validator."""
FAMILIES = {
    'type-b.html': ('Type B', 'B'),
    'type-c.html': ('Type C', 'C'),
    'type-d.html': ('Type D', 'D'),
    'exceptional.html': ('Exceptional Types', 'EFG'),
}
NAV = {
    'index.html': 'Introduction',
    'type-a.html': 'Type A principal blocks',
    'singular.html': 'Type A singular blocks',
    **{page: name for page, (name, _) in FAMILIES.items()},
    'references.html': 'References & methods',
}
LEGACY = 'other-types.html'
PAGES = (*NAV, LEGACY)

def record_page(record):
    family = record['lie_type'][0]
    if family == 'A':
        return 'type-a.html' if record['block'] == 'Principal' else 'singular.html'
    return next(page for page, (_, letters) in FAMILIES.items() if family in letters)
