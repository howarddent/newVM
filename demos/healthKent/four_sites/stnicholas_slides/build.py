# Builds stnicholas_ae.pptx (python-pptx): python3 build.py stnicholas_ae.pptx
# Maps come from map.py.
import sys, os
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.chart.data import CategoryChartData
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_LABEL_POSITION, XL_TICK_LABEL_POSITION

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1]

DARK = RGBColor(0x12, 0x30, 0x3A)
GAIN = RGBColor(0x1B, 0x7F, 0x5B)
LOSS = RGBColor(0xC8, 0x43, 0x2B)
SARRE = RGBColor(0xE8, 0xA3, 0x3D)
MUTED = RGBColor(0x5B, 0x66, 0x70)
CARD = RGBColor(0xEE, 0xF3, 0xF2)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
GREY = RGBColor(0xA9, 0xB4, 0xB8)
HEAD, BODY = 'Cambria', 'Calibri'

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
BLANK = prs.slide_layouts[6]


def bg(slide, color):
    f = slide.background.fill
    f.solid(); f.fore_color.rgb = color


def text(slide, x, y, w, h, runs, size=16, color=DARK, font=BODY, bold=False,
         align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, name=None, italic=False):
    """runs: str, or list of paragraphs; each paragraph a str or list of (text, opts) runs"""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name: tb.name = name
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    paras = runs if isinstance(runs, list) else [runs]
    for i, p in enumerate(paras):
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        para.alignment = align
        for r in (p if isinstance(p, list) else [(p, {})]):
            t, o = r
            run = para.add_run(); run.text = t
            f = run.font
            f.name = o.get('font', font); f.size = Pt(o.get('size', size))
            f.bold = o.get('bold', bold); f.italic = o.get('italic', italic)
            f.color.rgb = o.get('color', color)
        sp = [o['space'] for _, o in p if 'space' in o] if isinstance(p, list) else []
        if sp: para.space_after = Pt(sp[0])
    return tb


def title(slide, t, sub=None):
    text(slide, 0.6, 0.45, 12.1, 0.8, t, size=32, font=HEAD, bold=True, name='Title')
    if sub:
        text(slide, 0.6, 1.2, 12.1, 0.45, sub, size=16, color=MUTED, name='Subtitle')


def card(slide, x, y, w, h, fill=CARD, name=None):
    s = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    s.adjustments[0] = 0.06
    s.fill.solid(); s.fill.fore_color.rgb = fill; s.line.fill.background()
    s.shadow.inherit = False
    if name: s.name = name
    return s


def dot(slide, x, y, d, color, label, name=None):
    s = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x), Inches(y), Inches(d), Inches(d))
    s.fill.solid(); s.fill.fore_color.rgb = color; s.line.fill.background(); s.shadow.inherit = False
    if name: s.name = name
    tf = s.text_frame; tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]; p.alignment = PP_ALIGN.CENTER
    r = p.add_run(); r.text = label
    r.font.name = HEAD; r.font.bold = True; r.font.size = Pt(18); r.font.color.rgb = WHITE
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    return s


def footer(slide, t='Road-network drive times, Kent and Medway ICB; healthKent four_sites analysis, November 2026'):
    text(slide, 0.6, 7.0, 12.1, 0.3, t, size=10, color=MUTED, name='Footer')


def style_chart(ch):
    ch.font.name = BODY; ch.font.size = Pt(12); ch.font.color.rgb = MUTED


# 1 ---- title -------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, DARK)
text(s, 0.8, 1.6, 9.8, 1.6, 'Moving QEQM’s A&E to St Nicholas at Wade', size=44, font=HEAD, bold=True, color=WHITE, name='Title')
text(s, 0.8, 3.75, 11.5, 0.6, 'What it would do to access by car and by bus across Kent and Medway',
     size=22, color=RGBColor(0xCF, 0xE3, 0xE0), name='Subtitle')
text(s, 0.8, 5.6, 11.5, 0.5, 'Modelled on the OpenStreetMap road network and DfT bus timetables  ·  November 2026',
     size=14, color=GREY, name='Byline')
st = s.shapes.add_shape(MSO_SHAPE.STAR_5_POINT, Inches(11.1), Inches(0.9), Inches(1.2), Inches(1.2))
st.fill.solid(); st.fill.fore_color.rgb = SARRE; st.line.fill.background(); st.name = 'Site star'
s.notes_slide.notes_text_frame.text = (
    'Question: how would moving A&E from the current Queen Elizabeth the Queen Mother Hospital site in Margate '
    'to a new site at St Nicholas at Wade, the roundabout where the Thanet Way (A299) meets the A28, change access? '
    'All figures are modelled journeys, by car on the road network and by bus on DfT timetables, not measured ones.')

# 2 ---- the answer ---------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'St Nicholas improves every driving measure',
      'Today’s six A&Es, with St Nicholas at Wade in place of QEQM, compared with today')
stats = [('13.5 → 13.0', 'minutes', 'County mean drive to the nearest A&E (free-flow; peak 17.3 → 16.5)', DARK),
         ('15% → 7.7%', 'of people', 'More than 30 minutes from an A&E at weekday peak', GAIN),
         ('272k / 119k', 'people', 'Quicker by ~7 min (Canterbury district, north Dover) / slower by ~7 min (Thanet towns)', SARRE)]
for i, (big, unit, lab, col) in enumerate(stats):
    x = 0.6 + i * 4.1
    card(s, x, 2.0, 3.8, 3.9, name='Stat card %d' % (i + 1))
    text(s, x + 0.35, 2.35, 3.2, 1.0, big, size=40, font=HEAD, bold=True, color=col, name='Stat %d' % (i + 1))
    text(s, x + 0.35, 3.35, 3.2, 0.4, unit, size=16, color=MUTED, italic=True)
    text(s, x + 0.35, 3.95, 3.1, 1.7, lab, size=16)
text(s, 0.6, 6.25, 12.1, 0.5, [[('Weighted by expected heart attack and stroke admissions the gain is similar: ', {}),
                                 ('0.5–0.9 min better than today', {'bold': True}),
                                 (', where moving to Kent and Canterbury instead is about 1 min worse.', {})]], size=16)
footer(s)
s.notes_slide.notes_text_frame.text = (
    'The headline: a small improvement in the county average, a halving of the share of people more than 30 minutes '
    'away at peak, and roughly two people better off for every one worse off. Blue-light means: 11.1 today, 10.6 at St Nicholas.')

# 3 ---- map ----------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'Canterbury district gains most; Thanet pays less',
      'Change in free-flow minutes to the nearest A&E if QEQM’s A&E moved to St Nicholas at Wade')
pic = s.shapes.add_picture(os.path.join(HERE, 'map_freeflow.png'), Inches(0.6), Inches(1.85), width=Inches(8.4))
pic.name = 'Map of change in drive time'
x0 = 9.35
for i, (col, head, body) in enumerate([
        (GAIN, 'Green: quicker', 'Whitstable, Herne Bay and Canterbury city gain up to 12 minutes, using the Thanet Way and A28.'),
        (LOSS, 'Red: slower', 'Margate, Broadstairs and Ramsgate, which today sit next to QEQM, lose up to 11 minutes.'),
        (SARRE, 'Little change', 'South Dover, Folkestone and Swale stay nearer William Harvey or Medway either way.')]):
    y = 2.0 + i * 1.6
    sh = s.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x0), Inches(y + 0.05), Inches(0.32), Inches(0.32))
    sh.fill.solid(); sh.fill.fore_color.rgb = col; sh.line.fill.background(); sh.shadow.inherit = False
    text(s, x0 + 0.5, y, 3.3, 0.4, head, size=17, bold=True)
    text(s, x0 + 0.5, y + 0.42, 3.3, 1.1, body, size=14)
footer(s, 'Peak-hour map is the same pattern, stronger: gains and losses of up to 16 minutes')
s.notes_slide.notes_text_frame.text = (
    'Each LSOA is coloured by the change in its free-flow drive time to the nearest A&E. '
    'The gain is concentrated in Canterbury district, including Whitstable and Herne Bay; the loss in urban Thanet. '
    'At peak the pattern is the same with larger numbers (up to 16 minutes either way).')

# 4 ---- county means chart ------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'St Nicholas beats today and a move to K&C',
      'Kent and Medway mean minutes to the nearest A&E, population-weighted')
cd = CategoryChartData()
cd.categories = ['Free-flow', 'Weekday peak', 'Blue light']
cd.add_series('QEQM (today)', (13.5, 17.3, 11.1))
cd.add_series('St Nicholas instead', (13.0, 16.5, 10.6))
cd.add_series('K&C instead', (14.0, 17.9, 11.4))
cd.add_series('QEQM and K&C both', (12.1, 15.5, 9.9))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.6), Inches(1.85), Inches(8.2), Inches(4.9), cd)
gf.name = 'County mean chart'
ch = gf.chart; style_chart(ch)
ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.BOTTOM; ch.legend.include_in_layout = False
ch.legend.font.size = Pt(12)
for ser, col in zip(ch.series, [GREY, SARRE, LOSS, GAIN]):
    ser.format.fill.solid(); ser.format.fill.fore_color.rgb = col
plot = ch.plots[0]; plot.gap_width = 60; plot.overlap = -5
plot.has_data_labels = True
dl = plot.data_labels; dl.number_format = '0.0'; dl.number_format_is_linked = False
dl.position = XL_LABEL_POSITION.OUTSIDE_END; dl.font.size = Pt(11); dl.font.color.rgb = DARK
va = ch.value_axis; va.minimum_scale = 0; va.maximum_scale = 20; va.has_major_gridlines = True
va.major_gridlines.format.line.color.rgb = RGBColor(0xDD, 0xE3, 0xE3); va.format.line.fill.background()
va.tick_labels.font.size = Pt(11); va.has_title = False
ch.category_axis.tick_labels.font.size = Pt(12)
card(s, 9.2, 1.95, 3.55, 4.7, name='Chart commentary')
text(s, 9.5, 2.2, 3.0, 4.3, [
    [('St Nicholas', {'bold': True, 'color': SARRE, 'size': 18})],
    [('0.5–0.8 min better than today in every condition.', {'space': 10})],
    [('Kent and Canterbury', {'bold': True, 'color': LOSS, 'size': 18})],
    [('0.3–0.6 min worse than today: it gives Thanet’s nearby A&E away.', {'space': 10})],
    [('Keeping both', {'bold': True, 'color': GAIN, 'size': 18})],
    [('Best of all, 1.2–1.8 min better, but it adds a site rather than moving one.', {})]], size=15)
footer(s)
s.notes_slide.notes_text_frame.text = (
    'Small differences in a county-wide mean, because five of the six A&Es do not move and serve most of the county. '
    'The point is the ranking, which holds in all three speed scenarios.')

# 5 ---- district table ------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'Canterbury’s access improves sharply',
      'Mean minutes to the nearest A&E by district, free-flow (weekday peak)')
rows = [('District', 'Population', 'Today', 'St Nicholas', 'Change', 'Over 30 min at peak'),
        ('Canterbury', '162,100', '25.1 (32.1)', '15.7 (19.6)', '−9.4 (−12.5)', '63% → 2%'),
        ('Dover', '119,800', '24.8 (30.6)', '22.9 (27.8)', '−1.8 (−2.8)', '62% → 32%'),
        ('Swale', '158,400', '22.8 (28.7)', '22.5 (28.2)', '−0.3 (−0.5)', '43% → 37%'),
        ('Thanet', '142,700', '6.1 (8.7)', '10.9 (14.1)', '+4.8 (+5.4)', '0% → 0%')]
tbl = s.shapes.add_table(len(rows), 6, Inches(0.6), Inches(1.95), Inches(12.1), Inches(3.4))
tbl.name = 'District table'
t = tbl.table
for c, w in enumerate([2.4, 1.7, 1.9, 1.9, 2.0, 2.2]):
    t.columns[c].width = Inches(w)
for r, row in enumerate(rows):
    t.rows[r].height = Inches(0.66)
    for c, v in enumerate(row):
        cell = t.cell(r, c); cell.text = v
        cell.fill.solid(); cell.fill.fore_color.rgb = DARK if r == 0 else (CARD if r % 2 else WHITE)
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        cell.margin_left = Inches(0.15)
        p = cell.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.LEFT if c == 0 else PP_ALIGN.RIGHT
        f = p.runs[0].font; f.name = BODY; f.size = Pt(16); f.bold = (r == 0 or c == 0)
        f.color.rgb = WHITE if r == 0 else (GAIN if (c == 4 and v.startswith('−') and r == 1) else (LOSS if (c == 4 and r == 4) else DARK))
text(s, 0.6, 5.65, 12.1, 0.9, [[('Canterbury’s 162,000 people gain the most: ', {'bold': True}),
     ('at peak, nearly two in three are more than 30 minutes from an A&E today, and almost none would be with St Nicholas. '
      'Thanet’s loss is real but leaves every Thanet LSOA within 30 minutes.', {})]], size=16)
footer(s, 'Districts where the mean changes by more than 0.05 min. Folkestone and Hythe, Ashford and West Kent are unaffected.')
s.notes_slide.notes_text_frame.text = (
    'Dover gains mainly in the north of the district - Sandwich and Deal. Swale is effectively unchanged because '
    'most of it is nearer Medway either way; Faversham gains a little.')

# 6 ---- Thanet's cost --------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'Thanet’s cost is real but bounded',
      'Margate, Broadstairs and Ramsgate would lose a hospital on their doorstep')
cards = [('+4.8 min', 'average for Thanet residents, free-flow (+5.4 at peak)', LOSS),
         ('14 → 16 min', 'longest Thanet trip, free-flow (18 → 22 min at peak)', LOSS),
         ('0', 'Thanet LSOAs more than 30 minutes away, even at peak', GAIN),
         ('12,000', 'Thanet residents pushed past 20 minutes at peak', SARRE)]
for i, (big, lab, col) in enumerate(cards):
    x = 0.6 + (i % 2) * 4.1; y = 1.95 + (i // 2) * 2.45
    card(s, x, y, 3.8, 2.2, name='Thanet card %d' % (i + 1))
    text(s, x + 0.3, y + 0.25, 3.3, 0.8, big, size=36, font=HEAD, bold=True, color=col)
    text(s, x + 0.3, y + 1.1, 3.2, 1.0, lab, size=15)
card(s, 8.95, 1.95, 3.8, 4.65, fill=DARK, name='Context card')
text(s, 9.25, 2.2, 3.25, 4.2, [
    [('For comparison', {'bold': True, 'size': 18, 'color': SARRE, 'space': 8})],
    [('Moving the A&E to Kent and Canterbury instead would cost Thanet ', {}),
     ('+23.8 min', {'bold': True}), (' on average, with the town centres around 30 minutes from an A&E.', {'space': 8})],
    [('Blue-light ambulance times from anywhere in Thanet to St Nicholas stay under 14 minutes.', {})]],
    size=15, color=WHITE)
footer(s)
s.notes_slide.notes_text_frame.text = (
    'Thanet is the most deprived district in Kent and has the lowest car ownership, so the drive-time loss understates '
    'the effect on people who would travel by bus. Slides 8-10 cover the bus.')

# 7 ---- the trade-off ------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'Most of the gain for a fifth of the cost',
      'St Nicholas against K&C: change in mean free-flow minutes for Canterbury and Thanet residents, compared with today')
cd = CategoryChartData()
cd.categories = ['St Nicholas', 'Kent and Canterbury']
cd.add_series('Canterbury residents', (-9.4, -13.3))
cd.add_series('Thanet residents', (4.8, 23.8))
gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_CLUSTERED, Inches(0.6), Inches(1.85), Inches(8.2), Inches(4.8), cd)
gf.name = 'Trade-off chart'
ch = gf.chart; style_chart(ch)
ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.BOTTOM; ch.legend.include_in_layout = False
for ser, col in zip(ch.series, [GAIN, LOSS]):
    ser.format.fill.solid(); ser.format.fill.fore_color.rgb = col; ser.invert_if_negative = False
plot = ch.plots[0]; plot.gap_width = 50; plot.has_data_labels = True
dl = plot.data_labels; dl.number_format = '+0.0;−0.0'; dl.number_format_is_linked = False
dl.position = XL_LABEL_POSITION.OUTSIDE_END; dl.font.size = Pt(13); dl.font.bold = True; dl.font.color.rgb = DARK
va = ch.value_axis; va.minimum_scale = -20; va.maximum_scale = 30; va.major_unit = 10
va.major_gridlines.format.line.color.rgb = RGBColor(0xDD, 0xE3, 0xE3); va.tick_labels.font.size = Pt(11)
va.format.line.fill.background()
ca = ch.category_axis; ca.tick_labels.font.size = Pt(14); ca.reverse_order = True
from pptx.enum.chart import XL_TICK_LABEL_POSITION
ca.tick_label_position = XL_TICK_LABEL_POSITION.LOW
card(s, 9.2, 1.95, 3.55, 4.7, name='Trade-off commentary')
text(s, 9.5, 2.2, 3.0, 4.3, [
    [('Why St Nicholas works', {'bold': True, 'size': 18, 'color': DARK, 'space': 8})],
    [('QEQM sits among Thanet’s population; Canterbury is central to east Kent only by distance.', {'space': 8})],
    [('St Nicholas sits where the Thanet Way meets the A28, so Thanet, Canterbury and the north coast all stay close.', {'space': 8})],
    [('Dover and Swale gain little from either move: they are already near William Harvey or Medway.', {})]], size=15)
footer(s)
s.notes_slide.notes_text_frame.text = (
    'Canterbury residents keep about 70 per cent of the gain they would get from an A&E at K&C '
    '(9.4 of 13.3 minutes), while Thanet residents lose about a fifth as much (4.8 against 23.8 minutes). '
    'The four-hospital study placed its ideal east Kent site near Minster, a few km east of St Nicholas, '
    'because there each site was held to about a quarter of the population.')

# B1 ---- by bus: the reversal ---------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'By bus, Canterbury overtakes St Nicholas',
      'Change in the Kent and Medway mean journey to the nearest A&E, compared with today (minutes)')
cd = CategoryChartData()
cd.categories = ['By car (free-flow)', 'By bus (weekday morning)']
cd.add_series('St Nicholas instead', (-0.5, -1.5))
cd.add_series('K&C instead', (0.5, -5.0))
cd.add_series('QEQM and K&C both', (-1.4, -10.0))
gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(0.6), Inches(1.85), Inches(8.2), Inches(4.9), cd)
gf.name = 'Car against bus chart'
ch = gf.chart; style_chart(ch)
ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.BOTTOM; ch.legend.include_in_layout = False
ch.legend.font.size = Pt(12)
for ser, col in zip(ch.series, [SARRE, LOSS, GAIN]):
    ser.format.fill.solid(); ser.format.fill.fore_color.rgb = col; ser.invert_if_negative = False
plot = ch.plots[0]; plot.gap_width = 70; plot.overlap = -5; plot.has_data_labels = True
dl = plot.data_labels; dl.number_format = '+0.0;−0.0'; dl.number_format_is_linked = False
dl.position = XL_LABEL_POSITION.OUTSIDE_END; dl.font.size = Pt(12); dl.font.bold = True; dl.font.color.rgb = DARK
va = ch.value_axis; va.minimum_scale = -12; va.maximum_scale = 2; va.major_unit = 2
va.major_gridlines.format.line.color.rgb = RGBColor(0xDD, 0xE3, 0xE3); va.tick_labels.font.size = Pt(11)
va.format.line.fill.background()
ca = ch.category_axis; ca.tick_labels.font.size = Pt(13); ca.tick_label_position = XL_TICK_LABEL_POSITION.LOW
card(s, 9.2, 1.95, 3.55, 4.7, name='Bus commentary')
text(s, 9.5, 2.2, 3.0, 4.3, [
    [('A bus hub', {'bold': True, 'size': 18, 'color': DARK, 'space': 8})],
    [('Buses from Dover, Folkestone and Herne Bay meet in Canterbury.', {'space': 8})],
    [('St Nicholas has no stop: the nearest is 500 m away, on the 8, 8A, 8X and 36. With buses at the door it gains 3.0 min.', {'space': 8})],
    [('Today the county mean is 76 min by bus, 13.5 by car.', {})]], size=15)
footer(s, 'Bus: DfT Bus Open Data timetables, Tuesday 24 November 2026, departures every 5 min 07:00–10:00; median journey per LSOA')
s.notes_slide.notes_text_frame.text = (
    'By car, St Nicholas was the better move and K&C made things worse. By bus the order reverses: K&C improves the county mean '
    'by 5 minutes and St Nicholas by 1.5 (3.0 if buses stopped at the door). Bus journeys include walking to the stop, waiting, changes and walking to the door. '
    'Trains are not included.')

# B2 ---- by bus: map ---------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'By bus, the south and east gain through Canterbury',
      'Change in the median bus journey to the nearest A&E if QEQM’s A&E moved to St Nicholas at Wade')
pic = s.shapes.add_picture(os.path.join(HERE, 'map_bus.png'), Inches(0.6), Inches(1.85), width=Inches(8.4))
pic.name = 'Map of change in bus journey'
x0 = 9.35
for i, (col, head, body) in enumerate([
        (GAIN, 'Green: quicker', 'Canterbury district, and Dover and Folkestone, whose buses reach St Nicholas via Canterbury.'),
        (LOSS, 'Red: slower', 'Thanet’s towns, and Sandwich and Deal, whose buses run to Ramsgate rather than Canterbury.'),
        (SARRE, 'Scale', 'Changes reach 40–50 minutes either way, against 12 by car.')]):
    y = 2.0 + i * 1.6
    sh = s.shapes.add_shape(MSO_SHAPE.OVAL, Inches(x0), Inches(y + 0.05), Inches(0.32), Inches(0.32))
    sh.fill.solid(); sh.fill.fore_color.rgb = col; sh.line.fill.background(); sh.shadow.inherit = False
    text(s, x0 + 0.5, y, 3.3, 0.4, head, size=17, bold=True)
    text(s, x0 + 0.5, y + 0.42, 3.3, 1.1, body, size=14)
footer(s, 'Stops as today. Medians capped at 180 minutes. Note the colour scale is four times the car map’s.')
s.notes_slide.notes_text_frame.text = (
    'Each LSOA is coloured by the change in its median bus-and-walk journey to the nearest A&E. '
    'Unlike the car map, Dover and Folkestone gain, because their buses go to Canterbury, '
    'and the Sandwich and Deal area loses, because its buses go to Ramsgate and on to QEQM.')

# B3 ---- by bus: districts ------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'By bus, Thanet’s cost is much larger',
      'Mean of LSOA median bus journeys to the nearest A&E by district, minutes (share over an hour)')
rows = [('District', 'Population', 'Today', 'St Nicholas', 'At the door', 'K&C'),
        ('Canterbury', '162,100', '105 (100%)', '79 (86%)', '73 (58%)', '54 (43%)'),
        ('Dover', '119,800', '141 (100%)', '127 (100%)', '122 (100%)', '89 (81%)'),
        ('Folkestone and Hythe', '112,400', '118 (100%)', '112 (100%)', '109 (100%)', '87 (93%)'),
        ('Swale', '158,400', '120 (100%)', '119 (100%)', '119 (100%)', '113 (98%)'),
        ('Thanet', '142,700', '39 (8%)', '66 (64%)', '60 (54%)', '105 (100%)')]
tbl = s.shapes.add_table(len(rows), 6, Inches(0.6), Inches(1.95), Inches(12.1), Inches(3.6))
tbl.name = 'Bus district table'
t = tbl.table
for c, w in enumerate([3.0, 1.7, 1.85, 1.85, 1.85, 1.85]):
    t.columns[c].width = Inches(w)
for r, row in enumerate(rows):
    t.rows[r].height = Inches(0.6)
    for c, v in enumerate(row):
        cell = t.cell(r, c); cell.text = v
        cell.fill.solid(); cell.fill.fore_color.rgb = DARK if r == 0 else (CARD if r % 2 else WHITE)
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE; cell.margin_left = Inches(0.15)
        p = cell.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.LEFT if c == 0 else PP_ALIGN.RIGHT
        f = p.runs[0].font; f.name = BODY; f.size = Pt(16); f.bold = (r == 0 or c == 0 or r == 5)
        f.color.rgb = WHITE if r == 0 else (LOSS if (r == 5 and c >= 3) else DARK)
text(s, 0.6, 5.85, 12.1, 0.9, [[('Thanet: ', {'bold': True}),
     ('St Nicholas adds 27 minutes (21 if buses called at the door) and puts 91,000 people over an hour from an A&E '
      '(77,000; 11,000 today). K&C adds 66 minutes and puts all 143,000 over an hour. By car St Nicholas added 5.', {})]], size=16)
footer(s, 'Districts where any option changes the mean. Ashford changes by under a minute; West Kent and Medway are unaffected.')
s.notes_slide.notes_text_frame.text = (
    'Thanet is the district least able to absorb this: the most deprived in Kent, with the lowest car ownership. '
    'Overall by bus, St Nicholas makes 360,000 people quicker by 21 minutes and 141,000 slower by 32; '
    'K&C makes 400,000 quicker by 48 and 149,000 slower by 64.')

# 8 ---- what drive time doesn't cover ----------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'What the models do not tell us', 'Issues a decision would also need to weigh')
items = [('No trains', 'Rail timetables were not available. Rail would help journeys to Canterbury and Ashford more than to St Nicholas, which has no station.'),
         ('A new hospital', 'St Nicholas is greenfield: an A&E needs acute services beside it, and the bus network would change around it.'),
         ('Capacity and staffing', 'Waits, beds and workforce are not modelled; nor is ambulance turnaround.'),
         ('Wider reconfiguration', 'East Kent has consulted on single-site emergency options; this is a one-for-one move.')]
for i, (h, b) in enumerate(items):
    x = 0.6 + (i % 2) * 6.15; y = 1.95 + (i // 2) * 2.4
    card(s, x, y, 5.9, 2.1, name='Caveat card %d' % (i + 1))
    dot(s, x + 0.3, y + 0.35, 0.6, DARK, str(i + 1))
    text(s, x + 1.15, y + 0.35, 4.5, 0.5, h, size=20, font=HEAD, bold=True)
    text(s, x + 1.15, y + 0.9, 4.5, 1.1, b, size=15)
footer(s)
s.notes_slide.notes_text_frame.text = (
    'These are outside the model. The East Kent reconfiguration status should be checked against current trust and ICB papers.')

# 9 ---- method ------------------------------------------------------------------------
s = prs.slides.add_slide(BLANK); bg(s, WHITE)
title(s, 'How the figures were produced')
steps = [('Road network', 'Every drivable OpenStreetMap road in Kent and Medway, as a directed graph with one-way streets.'),
         ('Three speeds', 'Free-flow car speeds; a weekday morning peak tuned to DfT A-road speeds; blue light at 1.25 × free-flow, capped.'),
         ('Who travels', 'The 1,107 LSOAs’ mid-2024 populations, joined to the road network at 20 km/h.'),
         ('Which A&Es', 'Darent Valley, Medway, Maidstone, Tunbridge Wells and William Harvey, plus QEQM, St Nicholas or K&C. St Nicholas is the A299/A28 roundabout (TR 275 670).'),
         ('By bus', 'DfT Bus Open Data timetables for Tuesday 24 November 2026; walks to, between and from stops; median of journeys leaving every 5 min, 07:00–10:00.')]
for i, (h, b) in enumerate(steps):
    y = 1.45 + i * 1.02
    dot(s, 0.6, y + 0.05, 0.6, GAIN, str(i + 1))
    text(s, 1.45, y, 3.0, 0.6, h, size=20, font=HEAD, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    text(s, 4.4, y + 0.02, 8.3, 1.1, b, size=16)
text(s, 0.6, 6.55, 12.1, 0.4, 'Scripts and outputs: demos/healthKent/four_sites/ (new_site.py, pt_route.py, pt_new_site.py) in the newVM repository',
     size=12, color=MUTED, italic=True)
s.notes_slide.notes_text_frame.text = (
    'Times are to the nearest A&E from each LSOA’s label point, weighted by population unless stated. '
    'Admission weighting uses the healthKent expected heart attack and stroke admissions model.')

prs.save(OUT)
print('saved', OUT)
