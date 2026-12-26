"""Build atlas pages from the canonical catalog; no external dependencies."""
from pathlib import Path
from site_pages import FAMILIES, NAV, LEGACY, record_page
import html,json
from datetime import date
from urllib.parse import quote
ROOT=Path(__file__).resolve().parents[1]
catalog=json.loads((ROOT/'data/centers.json').read_text(encoding='utf-8'))
records=catalog['records']
snapshot_date=date.fromisoformat(catalog['snapshot_date']).strftime('%d %B %Y').lstrip('0')
esc=html.escape
def repo_link(path,label,folder=False):
    assert (ROOT/path).exists(),path
    kind='tree' if folder else 'blob'
    url=f'https://github.com/you-qi2121/small-quantum-group-center/{kind}/main/{quote(path,safe="/")}'
    return f'<a href="{url}">{esc(label)}</a>'
def fmt(v):return f'{v:,}' if isinstance(v,int) else '—'
def cell_module(constituents):
    terms = []
    for rep in constituents:
        weight = rep['weight']
        label = f"L({','.join(map(str, weight))})" if any(weight) else 'ℂ'
        multiplicity = rep['multiplicity']
        exponent = f'<sup>{multiplicity}</sup>' if multiplicity > 1 else ''
        terms.append(f'<span>{label}{exponent}</span>')
    return ' ⊕ '.join(terms)

def table(r):
    if not r['table'] and r['m']==8 and r['block']=='Principal':return '<p class="notice">Completed sl₈ certificate: all 68 obligations verified, with no unresolved or rejected cases. The principal-block center is G-invariant and has dimension 4,782,969 under the stated hypotheses. No full bigraded dimension table is bundled.</p>'
    if not r['table']:return '<p class="notice">Full bigraded table not bundled. The total uses the invariant-center dimension theorem; the flag certificate checks G-invariance.</p>'
    rows = r['table']
    width = max(map(len, rows))
    marked = {(cell['row'], cell['column']): cell['constituents']
              for cell in r.get('nontrivial_cells', [])}
    partial = {}
    exact_nontrivial = set()
    if r['lie_type'] == 'B4' and r['block'] == 'Principal':
        evidence = json.loads((ROOT/'data/verification/b4/certified-computation.json').read_text(encoding='utf-8'))
        higher = json.loads((ROOT/'data/verification/b4'/evidence['higher_certificate']).read_text(encoding='utf-8'))
        for entry in higher:
            if entry['dimension'] is None:
                a, b = entry['row'], entry['column']
                for position in {(a,b),(16-b,16-a)}:
                    assert rows[position[0]][position[1]] is None
                    exact_nontrivial.add(position)
                    partial[position] = [w for w in entry['weights'] if w['multiplicity']]
        for item in evidence['propagated_multiplicity_bounds']:
            if any(item['weight']):
                position = item['row'], item['column']
                if position in exact_nontrivial or rows[position[0]][position[1]] is not None:
                    continue
                partial.setdefault(position, []).append({
                    'weight': item['weight'], 'multiplicity': item['multiplicity_lower_bound']})
    if r['id'] == 'c4-principal':
        evidence = json.loads((ROOT/'data/verification/c4/certified-computation.json').read_text(encoding='utf-8'))
        # Unknown cell totals may still have an exact nontrivial part.
        for item in evidence['propagated_multiplicity_bounds']:
            pos = item['row'], item['column']
            if any(item['weight']) and item['multiplicity_lower_bound'] and rows[pos[0]][pos[1]] is None:
                partial.setdefault(pos, []).append({
                    'weight': item['weight'], 'multiplicity': item['multiplicity_lower_bound']})
        for cell in evidence['exact_nontrivial_cells']:
            pos = cell['row'], cell['column']
            if pos in partial:
                exact_nontrivial.add(pos)
    if r['lie_type'] == 'F4' and r['block'] == 'Principal':
        receipts = json.loads((ROOT/'data/verification/d4-f4/f4-weight-ranks.json').read_text(encoding='utf-8'))
        for receipt in receipts:
            row, column = receipt['row'], receipt['column']
            for a in range(row, width - column):
                b = a - row + column
                if rows[a][b] is not None:
                    continue
                for item in receipt['weights']:
                    if any(item['weight']) and item['lower'] > 0:
                        weight = tuple(item['weight'])
                        known = partial.setdefault((a, b), {})
                        known[weight] = max(known.get(weight, 0), item['lower'])
        partial = {
            position: [{'weight': weight, 'multiplicity': multiplicity}
                       for weight, multiplicity in sorted(known.items())]
            for position, known in partial.items()
        }
    legend = (' <span class="hodge-key">Numbered superscripts link to the <i>G</i>-module notes below.</span>'
              if marked or partial else '')
    cells = []
    decompositions = {}
    for a, row in enumerate(rows):
        cells.append(f'<tr><th scope="row">{a}</th>')
        for b, value in enumerate(row):
            coordinates = f'({a}, {b})'
            displayed = fmt(value) if value is not None else '?'
            position = a, b
            constituents = marked.get(position) or partial.get(position)
            if constituents or position in exact_nontrivial:
                incomplete = position in partial
                signature = tuple(sorted((tuple(rep['weight']), rep['multiplicity'])
                                         for rep in constituents))
                key = incomplete, position in exact_nontrivial, signature
                if key not in decompositions:
                    number = len(decompositions) + 1
                    decompositions[key] = (number, cell_module(constituents), [])
                number, _, degrees = decompositions[key]
                note_id = f"{r['id']}-module-{number}"
                degrees.append(f'<span>{coordinates}</span>')
                displayed += (f'<sup class="hodge-marker"><a href="#{note_id}" '
                              f'aria-label="G-module note {number} for cell {coordinates}">{number}</a></sup>')
            level = min(value or 0,60)/60
            cells.append(f'<td style="--level:{level}" title="{coordinates}">{displayed}</td>')
        cells.extend(['<td class="empty"></td>']*(width-len(row)))
        cells.append('</tr>')
    headers = ''.join(f'<th scope="col">{b}</th>' for b in range(width))
    notes = ''
    if decompositions:
        items = []
        for (incomplete, exact_part, _), (number, formula, degrees) in decompositions.items():
            note_id = f"{r['id']}-module-{number}"
            qualifier = ' <span class="muted">(known summands)</span>' if incomplete else ''
            if exact_part:
                has_nontrivial = bool(formula)
                formula = formula or 'Only trivial representations occur'
                qualifier = (' <span class="muted">(all nontrivial summands shown, invariant multiplicity unknown)</span>'
                             if has_nontrivial else ' <span class="muted">(multiplicity unknown)</span>')
            items.append(
                f'<li id="{note_id}" tabindex="-1"><div>{formula}{qualifier}'
                f'<div class="decomposition-degrees muted">{"".join(degrees)}</div></div></li>'
            )
        notes = (
            '<div class="cell-decompositions"><h3><i>G</i>-module decompositions</h3>'
            '<p class="muted">'
            'Highest weights use simple-root coordinates. Known summands give lower bounds on multiplicities.</p>'
            f'<ol>{"".join(items)}</ol></div>'
        )
    return (f'<div class="table-scroll"><table class="hodge"><caption>Bigraded dimensions{legend}</caption>'
            f'<thead><tr><th scope="col"><i>a</i> / <i>b</i></th>{headers}</tr></thead>'
            f'<tbody>{"".join(cells)}</tbody></table></div>{notes}')
def representation(r):
    def clean(s):
        return s.replace('\\mathbb{C}','ℂ').replace('\\left(','(').replace('\\right)',')').replace('\\alpha','α').replace('\\,',' ').replace('_{','').replace('}','')
    if not r['representations']:return ''
    return '<p class="muted">Highest weights below use simple-root coordinates, not Dynkin labels.</p><ul class="modules">'+''.join(f'<li><code>{esc(clean(t["highest_weight_latex"]))}</code><span>multiplicity {t["multiplicity"]} · dimension {t["dimension"]}</span></li>' for t in r['representations'])+'</ul>'
def card(r, heading="h2"):
    status=r['status'];flag='pending' if status.startswith('Project') or status.startswith('Partial') else ''
    title = f'sl<sub>{r["m"]}</sub>' if r['m'] else type_label(r)
    if not r['m'] and r['block'] == 'Singular':
        subset = ', '.join(map(str,r['parabolic_subset']))
        title += f' <span class="subset">J = {{{subset}}}</span>'
    block='Principal block' if r['block']=='Principal' else 'J = {'+', '.join(map(str,r['parabolic_subset']))+'}'
    if not r['m'] and r['block'] == 'Singular':
        block = 'Singular block'
    links=[repo_link('data/centers.json','Data in repository')]
    if r.get('table_file'):links.append(repo_link(r['table_file'],'Table (TeX)'))
    if r['m'] and 2<=r['m']<=8:
        links.append(repo_link(f'downloads/sl{r["m"]}.zip','Python package'))
    if r['m']==6 and r['block']=='Principal':
        links.extend([repo_link('packages/legacy/SL6_B2_CERTIFICATE.json','b=2 certificate'),
                      repo_link('packages/legacy/SL6_B3_CERTIFICATE.json','b=3 certificate'),
                      repo_link('packages/legacy','Code and matrix files',folder=True)])
    if r['m']==7 and r['block']=='Principal':
        links.extend([repo_link('packages/legacy/sl7_support_audit.json','Support audit'),
                      repo_link('packages/legacy/verify_sl7_support.py','Support verifier')])
    if r['m'] in (6,7) and r['block']=='Principal':
        m=r['m']
        links.extend([repo_link(f'data/verification/sl{m}/FLAG_INDUCTION_SL{m}_CERTIFICATE.json','Reproduced flag certificate'),
                      repo_link(f'data/verification/sl{m}','Matrix-input certificates',folder=True),
                      repo_link('packages/flag_induction','Flag code and matrices',folder=True)])
    if r['m']==8 and r['block']=='Principal':
        links.extend([repo_link('data/verification/sl8/FLAG_INDUCTION_SL8_CERTIFICATE.json','Completed certificate'),
                      repo_link('data/verification/sl8/SL8_VERIFIED_RANKS.csv','All 68 verified ranks'),
                      repo_link('data/verification/sl8/SL8_FINAL_REPORT.md','Proof report'),
                      repo_link('packages/sl8/README.md','Verification and reproduction'),
                      repo_link('downloads/sl8-proof-source.zip','Original verification source and case witnesses'),
                      repo_link('data/verification/sl8','Complete certificate evidence',folder=True),
                      '<a href="https://github.com/you-qi2121/small-quantum-group-center/releases/tag/sl8-complete-2026-12-13">Original matrix downloads</a>'])
    dimension = fmt(r['dimension'])
    invariant = fmt(r['invariant_dimension'])
    extent = ''
    if 'invariant_dimension_lower_bound' in r:
        if r['dimension'] is None:
            if r['invariant_dimension'] is None:
                invariant = f"≥ {fmt(r['invariant_dimension_lower_bound'])}"
            dimension = f"≥ {fmt(r['dimension_lower_bound'])}"
            subtotal = fmt(r['known_dimension_subtotal'])
            extent = f'<p class="muted">The exact cells have combined dimension {subtotal}. The representation list covers those cells. The bound above is for the entire invariant center.</p>'
        if r['lie_type'] == 'B4':
            extent = ('<p>Every diagonal entry is a copy of ℂ, spanned by a power of the Poisson bivector '
                      '(Lachowska–Qi II, Theorem 3.6). Superscripts link to the nontrivial decompositions.</p>'
                      '<h3>Multiplicity tables</h3>'
                      '<p class="muted">Each table gives the number of copies in every bidegree '
                      'under the graded Cartan comparison.</p>')
            modules = json.loads((ROOT/'data/verification/b4/cartan-multiplicities.json').read_text(encoding='utf-8'))
            adjoint = [[0]*(i+1) for i in range(17)]
            for cell in r['nontrivial_cells']:
                for t in cell['constituents']:
                    if t['weight']==[1,2,2,2]:
                        adjoint[cell['row']][cell['column']]=t['multiplicity']
            assert sum(map(sum,adjoint))==26
            modules.append(dict(table=adjoint,multiplicity=26))
            labels = ['Trivial representation', 'Vector representation · dimension 9', 'Adjoint representation · dimension 36']
            for label, module in zip(labels, modules):
                caption = f'{label} · {fmt(module["multiplicity"])} copies'
                grid = table(dict(id='b4-multiplicities', lie_type='B4', block='Multiplicity', table=module['table']))
                extent += (f'<details><summary>{caption} <span>＋</span></summary>'
                           + grid.replace('Bigraded dimensions', caption) + '</details>')
            links.extend([repo_link('data/verification/b4/README.md', 'Calculation and sources'),
                          repo_link('data/verification/b4/exterior.md', 'Exterior powers'),
                          repo_link('data/verification/b4/adjoint.md', 'Adjoint and symmetric square'),
                          repo_link('data/verification/b4/cartan.md', 'B₄ Cartan calculation'),
                          repo_link('data/verification/b4/cartan-multiplicities.json', 'Multiplicity tables'),
                          repo_link('data/verification/b4/additional-bgg.json', 'Additional differential ranks'),
                          repo_link('tools/b4_extension.py', 'Additional verifier'),
                          repo_link('data/verification/b4/certified-computation.json', 'Combined computation and bounds'),
                          repo_link('data/verification/b4/differential-certificate.json', 'Differential rank certificates'),
                          repo_link('data/verification/b4/higher-bgg.md', 'Higher BGG calculations'),
                          repo_link('data/verification/b4/higher-bgg.json', 'Exact rational ranks'),
                          repo_link('data/verification/b4/incoming-ranks.json', 'All interior incoming ranks'),
                          repo_link('tools/verify_b4.py', 'Python verifier')])
        elif r['lie_type'] == 'C4':
            extent = ('<p class="muted">The representation list covers all 153 cells. '
                      'Superscripts link to their decompositions.</p>'
                      '<h3>Multiplicity tables</h3><p class="muted">Under the graded Cartan comparison, '
                      'these three tables give the exact numbers of copies in every cell. '
                      'An entry of zero excludes only the indicated representation.</p>')
            modules = json.loads((ROOT/'data/verification/c4/cartan-multiplicities.json').read_text(encoding='utf-8'))
            labels = ['Trivial representation', 'L(ω₂) · dimension 27', 'L(ω₄) · dimension 42']
            for label, module in zip(labels, modules):
                caption = f'{label} · {fmt(module["multiplicity"])} copies'
                grid = table(dict(id='c4-multiplicities', lie_type='C4', table=module['table']))
                extent += (f'<details><summary>{caption} <span>＋</span></summary>'
                           + grid.replace('Bigraded dimensions', caption) + '</details>')
            links.extend([repo_link('data/verification/c4/README.md', 'Calculation and sources'),
                          repo_link('data/verification/c4/certified-computation.json', 'Chain dimensions and bounds'),
                          repo_link('data/verification/c4/differential-ranks.json', 'Differential ranks'),
                          repo_link('data/verification/c4/cartan-multiplicities.json', 'Multiplicity tables'),
                          repo_link('data/verification/c4/cartan.md', 'Graded comparison'),
                          repo_link('data/verification/c4/adjoint.md', 'Adjoint vanishing'),
                          repo_link('data/verification/c4/midpoints.md', 'Final 25 entries'),
                          repo_link('data/verification/c4/sign.md', 'Diagonal and Weyl sign'),
                          repo_link('data/verification/c4/c4_315.md', 'Dimension 315'),
                          repo_link('data/verification/c4/c4_308.md', 'Dimension 308'),
                          repo_link('tools/c4_bgg.py', 'BGG calculator'),
                          repo_link('tools/verify_c4.py', 'Python verifier')])
        else:
            links.extend([repo_link('data/verification/d4-f4/README.md', 'Calculation and sources'),
                          repo_link('data/verification/d4-f4/edges.json', 'Hodge entries'),
                          repo_link('data/verification/d4-f4/bgg-cells.json', 'BGG entries'),
                          repo_link('tools/verify_d4_f4_edges.py', 'Python verifier')])
        if r['lie_type'] == 'F4':
            links.append(repo_link('data/verification/d4-f4/f4-weight-ranks.json',
                                   'F4 weight computations'))
        if r['lie_type'] == 'D4':
            links.append(repo_link('data/verification/d4-f4/bgg-invariants.json',
                                   'Additional invariant multiplicities'))
            links.append(repo_link('data/verification/d4-f4/d4-nontrivial-vanishing.json',
                                   'Nontrivial-weight vanishing'))
            if r['dimension'] is None:
                links.append(repo_link('data/verification/d4-f4/d4-incoming-ranks.json',
                                       'Incoming BGG ranks'))
                links.append(repo_link('data/verification/d4-f4/d4-invariant-bounds.json',
                                       'Invariant rank bounds'))
    if r['lie_type']=='C3':
        links.extend([repo_link('data/verification/c3-singular/README.md','Symplectic calculation'),
                      repo_link('data/verification/c3-singular/ranks.json','Singular ranks and matrix digests'),
                      repo_link('tools/c3_singular.py','Python verifier')])
    if r['lie_type']=='D4' and r['block']=='Singular':
        subset = r['parabolic_subset']
        leaves = [1,3,4][:len(subset)-(2 in subset)]
        family = ''.join(map(str,sorted(leaves+([2] if 2 in subset else []))))
        links.extend([repo_link('data/verification/d4-singular/README.md','Parabolic calculation'),
                      repo_link(f'data/verification/d4-singular/j{family}.json','Ranks and matrix digests'),
                      repo_link('tools/d4_singular.py','Python verifier')])
    src=' · '.join(links)
    search=esc(' '.join(str(r.get(k,'')) for k in ['id','lie_type','m','block','status','source','g_action']).lower(),quote=True)
    if r['lie_type'] in ('C3','D4') and r['parabolic_subset']:
        subset = ','.join(map(str,r['parabolic_subset']))
        search += f' j = {{{subset}}} ' + subset.replace(',',', ') + ' ' + subset.replace(',','')
    return f'''<article class="record" id="{r['id']}" data-search="{search}" data-status="{esc(status)}">
<div class="record-top"><div><span class="eyebrow">{esc(r['lie_type'])} / {esc(block)}</span><{heading}>{title}</{heading}></div><span class="badge {flag}">{esc(status)}</span></div>
<div class="metrics"><div><span>Center dimension</span><strong>{dimension}</strong></div><div><span>G-invariant dimension</span><strong>{invariant}</strong></div><div><span>G-action</span><strong class="action">{esc(r['g_action'])}</strong></div></div>
<details><summary>Explore bigrading &amp; evidence <span>＋</span></summary>{table(r)}{extent}{representation(r)}<p class="muted">{esc(r['local_verification'])}</p><p class="muted">{esc(r['assumptions'])}</p><p class="source">{src}</p></details></article>'''
def refs():return '''<section class="references" id="references"><h2>Bibliography</h2>
<a id="ref-hlq-invariance" href="assets/papers/G_invariance_of_center.pdf">Hemelsoet–Lachowska–Qi <span>G-invariance of small quantum group centers in type A · Preliminary manuscript, 23 December 2026 · PDF ↓<br>Proofreading in progress; arXiv submission forthcoming.</span></a>
<a id="ref-hlq-principal" href="https://arxiv.org/abs/2612.22500">Hemelsoet–Lachowska–Qi <span>On the principal block center of u<sub>q</sub>(sl<sub>m</sub>) and diagonal coinvariants · arXiv:2612.22500 ↗</span></a>
<a id="ref-hlq-singular" href="https://arxiv.org/abs/2612.35117">Hemelsoet–Lachowska–Qi <span>On the singular block center of u<sub>q</sub>(sl<sub>m</sub>) and diagonal coinvariants · arXiv:2612.35117 ↗</span></a>
<a id="ref-bl" href="https://arxiv.org/abs/math/0609819">Bezrukavnikov–Lachowska <span>The small quantum group and the Springer resolution ↗</span></a>
<a id="ref-hv-bgg" href="https://arxiv.org/abs/1911.00871">Hemelsoet–Voorhaar <span>A computer algorithm for the BGG resolution ↗</span></a>
<a href="https://arxiv.org/abs/2205.05951">Bezrukavnikov, Boixeda Alvarez, Shan and Vasserot <span>A geometric realization of the center of the small quantum group ↗</span></a>
<a href="https://arxiv.org/abs/2104.09543">Boixeda Alvarez and Losev <span>Affine Springer Fibers, Procesi bundles, and Cherednik algebras ↗</span></a>
<a href="https://arxiv.org/abs/1604.07380">Lachowska–Qi I <span>Principal block in type A ↗</span></a>
<a id="ref-lq2" href="https://arxiv.org/abs/1703.02457">Lachowska–Qi II <span>Singular blocks ↗</span></a>
<a href="https://arxiv.org/abs/1912.08783">Lachowska–Qi <span>Derived center and the g-action ↗</span></a>
<a id="ref-hv-center" href="https://arxiv.org/abs/2104.05113">Hemelsoet–Voorhaar <span>BGG computations and Hochschild cohomology ↗</span></a>
<a href="https://arxiv.org/abs/2205.09700">Hemelsoet–Kivinen–Lachowska <span>Affine Springer fibers and invariant centers ↗</span></a></section>'''
grading_note = (
    '<p class="notice"><strong>Bigrading.</strong> The indices (<i>i</i>, <i>j</i>) denote the degrees in '
    '<span class="math">H<sup>i</sup>(X, ∧<sup>j</sup>T<sub>X</sub>)<sub>−i−j</sub></span>, '
    'where X is the cotangent bundle of the relevant flag variety. '
    'The tables use row <i>a</i> = (<i>i</i> + <i>j</i>)/2 and column <i>b</i> = (<i>j</i> − <i>i</i>)/2 '
    'as in equation (1.1) of the <a href="https://arxiv.org/abs/2612.22500">principal-block paper</a> '
    'and equation (6.1) of the <a href="assets/papers/G_invariance_of_center.pdf#page=16">G-invariance manuscript</a>.</p>'
)

def type_a_theorem(principal=False):
    formula = ('𝔷<sub>0</sub> = 𝔷<sub>0</sub><sup>G</sup> ≅ DH<sub>m</sub>' if principal else
               '𝔷<sub>[λ]</sub> = 𝔷<sub>[λ]</sub><sup>G</sup> ≅ DH<sub>m</sub><sup>W<sub>P</sub></sup>')
    detail = ('For the principal block, W<sub>P</sub> = {1}, so its center is the full space of diagonal harmonics and has dimension (m + 1)<sup>m−1</sup>.' if principal else
              'Here W<sub>P</sub> is the Young subgroup stabilizing the block label (up to conjugacy), and DH<sub>m</sub> denotes the diagonal harmonics. This applies to every parabolic type, including the principal block W<sub>P</sub> = {1}.')
    return f'''<section class="method-section theorem" id="type-a-theorem"><p class="eyebrow">THEOREM / ALL RANKS</p><h2>Every type A block center is G-invariant.</h2>
<p>Let G = SL<sub>m</sub>(ℂ), m ≥ 2, and let q have odd order ℓ &gt; m with gcd(ℓ, m) = 1, using the small quantum group with K<sub>i</sub><sup>ℓ</sup> = 1. The quantum Frobenius action of G on every block center of u<sub>q</sub>(sl<sub>m</sub>) is trivial.</p>
<div class="equation math-scroll">{formula}</div><p>{detail}</p>
<p>The displayed identification is a vector-space isomorphism. As an algebra, DH<sub>m</sub><sup>W<sub>P</sub></sup> carries the transported differential-operator product with the Todd correction described in Corollary 6.3; for the principal block the Todd operator is the identity. The geometric bigrading is 𝔷<sub>P</sub><sup>a,b</sup> ≅ (DH<sub>m</sub><sup>W<sub>P</sub></sup>)<sup>N<sub>P</sub>−a,b</sup>, where N<sub>P</sub> = dim(G/P).</p>
<p class="source">Hemelsoet–Lachowska–Qi: <a href="assets/papers/G_invariance_of_center.pdf#page=2">Theorem 1.1</a>, <a href="assets/papers/G_invariance_of_center.pdf#page=16">Corollary 6.2</a> and <a href="assets/papers/G_invariance_of_center.pdf#page=17">Corollary 6.3</a> of <em>G-invariance of small quantum group centers in type A</em>. Preliminary manuscript dated 23 December 2026; proofreading in progress, with arXiv submission forthcoming. See also the <a href="https://arxiv.org/abs/2612.22500">principal-block paper</a> and <a href="https://arxiv.org/abs/2612.35117">singular-block paper</a>.</p></section>'''

def shell(file,title,desc,body):
    if file != LEGACY:
        body = body.replace('</section>', '</section>' + grading_note, 1)
    nav=''.join(f'<a href="{f}"'+(' aria-current="page"' if file==f else '')+f'><span>{n:02}</span>{esc(name)}</a>' for n,(f,name) in enumerate(NAV.items()))
    return f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="description" content="{esc(desc,quote=True)}"><title>{esc(title)} · Small Quantum Group Center Atlas</title><link rel="stylesheet" href="assets/style.css?v=families"><script src="assets/app.js?v=families" defer></script></head>
<body><a class="skip" href="#main">Skip to content</a><header><a class="brand" href="index.html"><img class="brand-logo" src="assets/atlas-logo.jpeg" width="80" height="80" alt="Small Quantum Group Center Atlas logo"><span>SMALL QUANTUM GROUP<br><b>CENTER ATLAS</b></span></a><span class="header-note">A computational research database</span><a class="repo" href="https://github.com/you-qi2121/small-quantum-group-center">Code &amp; data ↗</a></header>
<div class="layout"><aside><nav aria-label="Main navigation">{nav}</nav><div class="aside-note"><span class="dot"></span> Computational data snapshot<br><strong>{snapshot_date}</strong><p>Repository data and code.<br>Explicit verification scope.</p></div></aside><main id="main">{body}</main></div>
<footer><span>Small Quantum Group Center Atlas<br>Webpage created and maintained by Nicolas Hemelsoet, Anna Lachowska and You Qi using Codex.</span><span><a href="references.html">References &amp; methods</a> · <a href="index.html#acknowledgments">Acknowledgments</a> · <a href="PROVENANCE.md">Attribution</a> · <a href="data/README.md">Data conventions</a> · <a href="README.md">Reproduction guide</a></span></footer></body></html>'''
intro='''<section class="hero"><img class="hero-logo" src="assets/atlas-logo.jpeg" width="280" height="280" alt="Center of small quantum groups: interlaced blue and gold graph surrounding a stylized Z"><p class="eyebrow">00 / THE DATABASE</p><h1>The center,<br><em>with its symmetries.</em></h1><p class="lead">An atlas of the <i>G</i>-structure on <span class="math">𝔷<sub>0</sub>(𝔤)</span>, the center of the principal block of the small quantum group. Explore computed representations, bigradings, and the code behind the evidence.</p><div class="hero-actions"><a class="button" href="type-a.html">Explore type A <span>↗</span></a><a href="data/centers.json" download>Download the catalog ↓</a></div><div class="dynkin" aria-label="Dynkin diagram of type A6"><span></span><span></span><span></span><span></span><span></span><span></span></div><span class="diagram-label">A<sub>6</sub> &nbsp; / &nbsp; sl<sub>7</sub></span></section>
<section class="stat-strip"><div><strong>2 — 8</strong><span>Type A sizes in the principal-block catalog</span></div><div><strong>44</strong><span>Block records with repository data</span></div><div><strong>7</strong><span>Rank-specific Python interfaces</span></div></section>
<section class="two-col"><div><p class="eyebrow">THE QUESTION</p><h2>How does <i>G</i> act<br>on the center?</h2></div><div><p>The adjoint action of Lusztig’s big quantum group induces the classical Lie algebra action on the center. We record its irreducible constituents, including the trivial representation, alongside the natural bigrading.</p><div class="equation">𝔷<sub>0</sub>(𝔤) ≅ ⨁<sub>λ</sub> L(λ)<sup>⊕ m<sub>λ</sub></sup></div><p>The invariant center counts the trivial constituents. In type A, we have proved that every block center is G-invariant in every rank under the stated root-of-unity hypotheses, and is identified with DH<sub>m</sub><sup>W<sub>P</sub></sup>. See the <a href="type-a.html#type-a-theorem">principal-block theorem</a>, its <a href="singular.html#type-a-theorem">singular-block form</a>, and the <a href="references.html#ref-hlq-invariance">preliminary G-invariance manuscript</a>. Nontrivial representations occur in <a href="type-b.html">type B</a>, <a href="type-c.html">type C</a>, <a href="type-d.html">type D</a> and the <a href="exceptional.html">exceptional types</a>.</p><p>The subscript 0 means the principal block; it does not mean the center of the entire small quantum group. Singular-block records specify a parabolic subset separately.</p></div></section>
<section class="two-col"><div><p class="eyebrow">READING THE EVIDENCE</p><h2>Results you can trace.</h2></div><div><p><b>Published computation</b> means a table imported from a cited source. Each record describes the checks, including the independent recomputation of both published C₃ tables.</p><p><b>Reproduced certificate</b> marks the recovered sl<sub>6</sub> and sl<sub>7</sub> flag-induction verifiers, rerun successfully here. Matrix witnesses and exhaustive support are checked; rational PBW audits are read from saved reports. The stated geometric premises and invariant-center dimension formula remain explicit.</p><p><b>Completed certificate</b> records the completed sl<sub>8</sub> proof: all 68 obligations verified and final support trivial. Publication authenticates the saved evidence; the full numerical replay is separate.</p><p><b>Partial computation</b> retains known entries and displays unknown entries as “?”. No subtotal is presented as the full dimension.</p><p>Geometric identifications retain the hypotheses of their sources. In the current type-A manuscript: odd root order ℓ &gt; m, with gcd(ℓ,m)=1. The G-action is distinct from the Lefschetz sl<sub>2</sub>-action.</p></div></section>
<section class="downloads"><div><p class="eyebrow">OPEN DATA</p><h2>Take the mathematics with you.</h2><p>Portable records with provenance, dimensions, and representation data.</p></div><div><a href="data/centers.json" download>JSON ↓</a><a href="data/centers.csv" download>CSV ↓</a><a href="data/centers.sqlite" download>SQLite ↓</a></div></section>''' + '<p id="references"><a href="references.html">Read the computation methods and references →</a></p>' + '''<section class="two-col" id="acknowledgments"><div><p class="eyebrow">SUPPORT</p><h2>Acknowledgments</h2></div><div><p>We gratefully acknowledge the support of the Simons Collab-JHU Researcher Workspace provided by OpenAI and the National Science Foundation (DMS-2401376).</p></div></section>'''
intro=intro.replace('<strong>44</strong>',f'<strong>{len(records)}</strong>')
(ROOT/'index.html').write_text(shell('index.html','Introduction','G-structure on the center of small quantum groups.',intro),encoding='utf-8')
sl9_11_note = (
    '<p class="notice" id="sl9-sl11"><strong>SL₉, SL₁₀ and SL₁₁.</strong> '
    'Under the stated geometric and root-of-unity hypotheses, <i>G</i> acts trivially on each principal-block center. '
    'Flag and Grassmannian projections reduce the remaining calculation to 56 BGG checks in size five and 23 in size six. '
    + repo_link('verification/sl9-sl11', 'Verification code, assumptions and run instructions ↗', folder=True)
    + '</p>'
)
pages=[('type-a.html','01','Type A principal blocks','The theorem in every rank, with principal-block records for sl₂–sl₈ and verification code for SL₉–SL₁₁.','G-invariance and diagonal harmonics in every rank.',[r for r in records if r['m'] in range(2,9) and r['block']=='Principal'],sl9_11_note+'''<div class="notice">The recovered sl₆ and sl₇ flag-induction verifiers pass: two matrix inputs for sl₆ and thirteen for sl₇, together with exhaustive support. Code, matrices and rerun certificates are in the repository and the rank downloads. The completed sl₈ certificate verifies all 68 required obligations and proves G-invariance under the stated hypotheses. Each publication build reruns the sl₆/sl₇ verifiers and checks the saved complete sl₈ evidence; the full sl₈ numerical computation is a separate reproduction step.</div>'''),
('singular.html','02','Type A singular blocks','The theorem for every parabolic type, with computed records indexed by stabilizers J.','G-invariance and parabolic diagonal harmonics.',[r for r in records if r['m'] and r['block']=='Singular'],'''<div class="notice">J lists simple reflections generating the stabilizer in the source convention. Equivalent blocks may appear under several subsets; these are source records, not a count of distinct block classes. Published projective-space computations extend beyond sl₅.</div>'''),
]
def type_label(r):
    t = r['lie_type']
    return f'{esc(t[0])}<sub>{esc(t[1:])}</sub>'

empty_results = '<p id="empty" hidden>No matching records. Try another type or clear the filters.</p>'

def filters(rows):
    if len({r['status'] for r in rows}) < 2:
        return ('<div class="filters"><label>Find a record<input id="search" type="search" '
                'placeholder="Search type, block or author…"></label>'
                f'<span id="count" aria-live="polite">{len(rows)} records</span></div>')
    return '<div class="filters"><label>Find a record<input id="search" type="search" placeholder="Search type, block, author, status…"></label><label>Evidence<select id="status"><option value="">All records</option>'+''.join(f'<option>{esc(s)}</option>' for s in sorted(set(r['status'] for r in rows)))+'</select></label><span id="count" aria-live="polite">'+str(len(rows))+' records</span></div>'

def parabolic_index(items):
    triality = items[0]["lie_type"]=="D4"
    families = {}
    for item in items:
        subset = item['parabolic_subset']
        key = (len(subset),2 in subset) if triality else tuple(subset)
        families.setdefault(key,[]).append(item)
    lines = []
    for group in families.values():
        r = group[0]
        assert all((s['dimension'],s['invariant_dimension'])==
                   (r['dimension'],r['invariant_dimension']) for s in group)
        links = ' &nbsp; '.join(f'<a href="#{s["id"]}">{{{", ".join(map(str,s["parabolic_subset"]))}}}</a>'
                               for s in group)
        lines.append(f'<tr><th scope="row">{links}</th><td>{fmt(r["dimension"])}</td>'
                     f'<td>{fmt(r["invariant_dimension"])}</td></tr>')
    intro = ('<p class="muted">Node 2 is central. Triality permutes the outer nodes 1, 3 and 4. '
            'Each row groups subsets related by triality. Select a subset to see its bigrading. '
            'Different subsets can describe equivalent blocks.</p>' if triality else
            '<p class="muted">Node 3 is long. The only nontrivial constituent is the 14-dimensional '
            'module L(1,2,1) in simple-root coordinates. Select a subset to see its bigrading.</p>')
    return (intro + '<div class="table-scroll"><table class="parabolics"><thead><tr>'
            '<th scope="col">Stabilizer subset <i>J</i></th><th scope="col">Center</th>'
            '<th scope="col">G-invariants</th></tr></thead><tbody>'+''.join(lines)+'</tbody></table></div>')

def family_body(file,rows):
    no = list(NAV).index(file)
    title = NAV[file]
    groups = [(block, [r for r in rows if r['block'] == block])
              for block in ('Principal', 'Singular')]
    groups = [(block, items) for block, items in groups if items]
    jumps = ''.join(f'<a href="#{block.lower()}">{block} block{"s" if len(items)>1 else ""} ({len(items)})</a>'
                       for block,items in groups)
    body = (f'<section class="page-heading"><p class="eyebrow">{no:02} / COMPUTED RECORDS</p>'
            f'<h1>{title}</h1><p class="lead">{family_leads[file]}</p>'
            f'<p class="method-jumps family-jumps">{jumps}</p></section>')
    if file == 'type-b.html':
        b4 = next(r for r in rows if r['id']=='b4-principal')
        entries = [v for row in b4['table'] for v in row]
        body += (f'<p class="family-note"><a href="#b4-principal">B₄ principal block</a> · '
                 f'All {len(entries)} entries are determined under the graded Cartan comparison. '
                 f'The center has dimension {fmt(b4["dimension"])}, with {fmt(b4["invariant_dimension"])} trivial summands, '
                 '625 copies of the vector representation and 26 copies of the adjoint representation.</p>')
    if file == 'type-c.html':
        c4 = next(r for r in rows if r['id']=='c4-principal')
        entries = [v for row in c4['table'] for v in row]
        body += (f'<p class="family-note"><a href="#c4-principal">C₄ principal block</a> · '
                 f'{sum(v is not None for v in entries)} of {len(entries)} cell totals are exact. '
                 'Under the graded comparison the center contains 6,561 trivial summands, '
                 '417 copies of the 27-dimensional representation and 162 of the 42-dimensional representation. '
                 f'The full center has dimension {fmt(c4["dimension"])}.</p>')
    if len(rows)>1:
        body += filters(rows)
    for block,items in groups:
        items = sorted(items,key=lambda r:(r['lie_type'][0],int(r['lie_type'][1:]),
                                           len(r['parabolic_subset']),r['parabolic_subset']))
        body += (f'<section class="block-group" id="{block.lower()}">'
                 f'<h2>{block} block{"s" if len(items)>1 else ""}</h2>')
        if file in ('type-c.html','type-d.html') and block=='Singular':
            body += parabolic_index(items)
        elif block == 'Singular':
            body += '<p class="muted">The subset <i>J</i> indexes the stabilizer in the numbering of the cited source.</p>'
        body += '<div class="records">'+''.join(card(r,'h3') for r in items)+'</div></section>'
    return body + empty_results

family_leads = {
    'type-b.html': 'Published decompositions for B₂ and B₃, and partial results for B₄.',
    'type-c.html': 'The C₃ principal and seven singular blocks, with the complete C₄ principal block.',
    'type-d.html': 'Bigraded dimensions and G-modules for the D₄ principal block and all 15 nonempty standard parabolic subsets.',
    'exceptional.html': 'Partial results for F₄ and published decompositions for G₂.',
}

for file,no,title,desc,sub,rows,note in pages:
    body=f'<section class="page-heading"><p class="eyebrow">{no} / COMPUTED RECORDS</p><h1>{title}</h1><p class="lead">{sub}</p><p>{desc}</p></section>'
    if file in ('type-a.html', 'singular.html'):
        body += type_a_theorem(principal=(file == 'type-a.html'))
    if file != 'type-a.html':
        body += note
    body += filters(rows) + '<div class="records">'+''.join(card(r) for r in rows)+'</div>' + empty_results
    if file == 'type-a.html':
        body += note
        body += '''<section class="two-col"><div><p class="eyebrow">REPRODUCE</p><h2>One interface per size.</h2></div><div><pre><code>python -m packages.sl6 verify-flag --output run-sl6-flag
python -m packages.sl7 verify-flag --output run-sl7-flag
python -m packages.sl8 verify-certificate</code></pre><p>These commands replay the recovered flag-induction certificates in fresh output directories. The sl₈ command checks the saved completed certificate, its 68 case records, rank arithmetic, support receipt and source hashes. It does not rerun the full numerical computation. The sl₈ download includes the original verification source and case witnesses; the reproduction guide identifies the additional original matrix data. See the reproduction guide for mathematical premises and verification limits.</p><a href="https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/ARTIFACTS.md">Browse data, code and certificates ↗</a></div></section>'''
    (ROOT/file).write_text(shell(file,title,desc,body),encoding='utf-8')
methods=(ROOT/'tools/methods_content.html').read_text(encoding='utf-8')
methods=methods.replace('<!-- TYPE_A_THEOREM -->', type_a_theorem())+refs()
(ROOT/'references.html').write_text(shell('references.html','References & methods','BGG resolutions in types A2, B2 and G2, computation methods and references.',methods),encoding='utf-8')
directory = []
for file,(title,letters) in FAMILIES.items():
    rows = [r for r in records if record_page(r)==file]
    (ROOT/file).write_text(shell(file,title,family_leads[file],family_body(file,rows)),encoding='utf-8')
    directory.append(f'<a data-family="{letters.lower()}" href="{file}">{title}<span>{family_leads[file]}</span></a>')

# Old links with fragments route directly to the corresponding family. The
# bare URL still provides useful, accessible links without JavaScript.
body = ('<section class="page-heading"><p class="eyebrow">COMPUTED RECORDS</p>'
        '<h1>Browse by Lie type</h1></section><div class="references">' + ''.join(directory) + '</div>')
(ROOT/LEGACY).write_text(shell(LEGACY,'Browse by Lie type','Block centers by family.',body),encoding='utf-8')
print(f'Built {len(NAV)} atlas pages and the legacy directory.')
