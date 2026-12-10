from pathlib import Path
import math
import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT=Path(__file__).resolve().parents[2]
RES=ROOT/'results/publication_additions'
OUT=ROOT/'tables/publication_additions/Word'; OUT.mkdir(parents=True,exist_ok=True)

FONT='Arial'

def set_repeat(row):
    trPr=row._tr.get_or_add_trPr(); el=OxmlElement('w:tblHeader'); el.set(qn('w:val'),'true'); trPr.append(el)

def shade(cell, fill):
    tcPr=cell._tc.get_or_add_tcPr(); shd=tcPr.find(qn('w:shd'))
    if shd is None: shd=OxmlElement('w:shd'); tcPr.append(shd)
    shd.set(qn('w:fill'),fill)

def borders(cell, color='A6ADB4', size='4'):
    tcPr=cell._tc.get_or_add_tcPr(); tb=tcPr.find(qn('w:tcBorders'))
    if tb is None: tb=OxmlElement('w:tcBorders'); tcPr.append(tb)
    for edge in ('top','left','bottom','right','insideH','insideV'):
        e=tb.find(qn('w:'+edge))
        if e is None: e=OxmlElement('w:'+edge); tb.append(e)
        e.set(qn('w:val'),'single'); e.set(qn('w:sz'),size); e.set(qn('w:color'),color)

def set_cell_text(cell,text,bold=False,size=6.8,align=WD_ALIGN_PARAGRAPH.LEFT,color='000000'):
    cell.text=''
    p=cell.paragraphs[0]; p.alignment=align; p.paragraph_format.space_after=Pt(0); p.paragraph_format.space_before=Pt(0)
    r=p.add_run(str(text)); r.bold=bold; r.font.name=FONT; r.font.size=Pt(size); r.font.color.rgb=RGBColor.from_string(color)
    cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER

def base_doc(title):
    d=Document(); sec=d.sections[0]; sec.orientation=WD_ORIENT.LANDSCAPE
    sec.page_width=Inches(11.69); sec.page_height=Inches(8.27)
    sec.left_margin=sec.right_margin=Inches(.32); sec.top_margin=sec.bottom_margin=Inches(.20)
    st=d.styles['Normal']; st.font.name=FONT; st.font.size=Pt(8)
    p=d.add_paragraph(); p.paragraph_format.space_after=Pt(4)
    r=p.add_run(title); r.bold=True; r.font.name=FONT; r.font.size=Pt(9)
    return d

def add_section_label(d,text):
    p=d.add_paragraph(); p.paragraph_format.space_before=Pt(3); p.paragraph_format.space_after=Pt(2)
    r=p.add_run(text); r.bold=True; r.font.name=FONT; r.font.size=Pt(8)

def add_table(d,df,headers=None,widths=None,font=6.5):
    headers=headers or list(df.columns)
    t=d.add_table(rows=1,cols=len(headers)); t.alignment=WD_TABLE_ALIGNMENT.CENTER; t.autofit=False
    for j,h in enumerate(headers):
        set_cell_text(t.rows[0].cells[j],h,bold=True,size=font,align=WD_ALIGN_PARAGRAPH.CENTER,color='FFFFFF'); shade(t.rows[0].cells[j],'3F5363'); borders(t.rows[0].cells[j])
        if widths: t.rows[0].cells[j].width=Inches(widths[j])
    set_repeat(t.rows[0])
    for i,row in df.iterrows():
        cells=t.add_row().cells
        for j,h in enumerate(headers):
            val=row.iloc[j]
            if pd.isna(val): val='—'
            set_cell_text(cells[j],val,size=font,align=WD_ALIGN_PARAGRAPH.LEFT if j<3 else WD_ALIGN_PARAGRAPH.CENTER)
            if widths: cells[j].width=Inches(widths[j])
            borders(cells[j],color='D1D5D8',size='3')
            if len(t.rows)%2==1: shade(cells[j],'F5F7F8')

def add_notes(d,text):
    p=d.add_paragraph(); p.paragraph_format.space_before=Pt(3); p.paragraph_format.space_after=Pt(0)
    p.paragraph_format.line_spacing=Pt(7)
    r=p.add_run('Notes: '); r.bold=True; r.font.name=FONT; r.font.size=Pt(7)
    r=p.add_run(text); r.font.name=FONT; r.font.size=Pt(7)

def p3(x):
    if pd.isna(x): return '—'
    if x<.001: return '<0.001'
    return f'{x:.3f}'
def f3(x): return '—' if pd.isna(x) else f'{x:.3f}'
def ci(hr,lo,hi): return f'{hr:.3f} ({lo:.3f}–{hi:.3f})' if all(pd.notna([hr,lo,hi])) else '—'
outmap={'all_death':'All-cause mortality','cvd_death':'Cardiovascular mortality'}
index_label={'mAHEI2010':'modified AHEI-2010','HEI2020':'HEI-2020','DASH':'DASH','aMED':'aMED','PDI':'PDI','hPDI':'hPDI','uPDI':'uPDI','PHDI':'PHDI','DII':'DII','CDAI':'CDAI','DI-GM':'DI-GM','NOVA-UPF':'NOVA-UPF','FII':'FII','KDR':'KDR'}

# S12
q=pd.read_csv(RES/'FULL14_QUARTILE_ASSOCIATION.csv')
qout=pd.DataFrame({
 'Outcome':q.outcome.map(outmap),'Diet index':q.index_label,'Contrast':q.contrast,
 'N':q.N.map(lambda x:f'{x:,}'),'Deaths':q.events.map(lambda x:f'{x:,}'),
 'HR (95% CI)': [ci(*v) for v in zip(q.HR,q.CI_low,q.CI_high)],
 'P value':q.p.map(p3),'Q4 FDR q':q.q_Q4_BH.map(p3),
 'P for trend':q.p_trend.map(p3),'Trend FDR q':q.q_trend_BH.map(p3)
})
d=base_doc('Supplementary Table S12. Survey-weighted quartile associations for all 14 dietary indices.')
add_table(d,qout,widths=[1.10,1.10,.75,.55,.55,1.35,.68,.68,.72,.72],font=6.4)
add_notes(d,'Model B adjusted for age, sex, race and ethnicity, education, poverty-to-income ratio, smoking, alcohol use, physical activity, total energy intake, NHANES cycle, and categorical CKM stage. Quartiles were defined from the survey-weighted directed score distribution; Q4 therefore represents the prespecified favorable direction except KDR, for which higher values indicate a more ketogenic diet. BH-FDR was applied separately by outcome to Q4-versus-Q1 tests and trend tests across 14 indices. Event counts are unweighted.')
d.save(OUT/'Supplementary_Table_S12_Quartile_Associations.docx')

# S13
ph=pd.read_csv(RES/'FULL14_PH_DIAGNOSTICS.csv')
phout=pd.DataFrame({'Outcome':ph.outcome.map(outmap),'Diet index':ph['index'].map(index_label),'Score-specific PH P':ph.score_PH_p.map(p3),'Score-specific FDR q':ph.score_PH_q_BH.map(p3),'Global PH P':ph.global_PH_p.map(p3),'Material score PH evidence':ph.material_score_PH_evidence.map(lambda x:'Yes' if x else 'No'),'Status':ph.status})
fg=pd.read_csv(RES/'FULL14_FINE_GRAY_SENSITIVITY.csv')
fgout=pd.DataFrame({'Diet index':fg['index'].map(index_label),'N':fg.N.map(lambda x:f'{x:,}'),'CVD deaths':fg.CVD_events.map(lambda x:f'{x:,}'),'Subdistribution HR (95% CI)':[ci(*v) for v in zip(fg.sHR,fg.CI_low,fg.CI_high)],'P value':fg.p.map(p3),'FDR q':fg.q_BH.map(p3),'Status':fg.status})
cd=pd.read_csv(RES/'CDAI_TIME_SEGMENT_SENSITIVITY.csv')
cdout=pd.DataFrame({'Outcome':['All-cause mortality']*len(cd),'Diet index':cd['index'],'Follow-up segment':cd.period,'N at risk':cd.N_at_risk.map(lambda x:f'{x:,}'),'Deaths':cd.events.map(lambda x:f'{x:,}'),'HR (95% CI)':[ci(*v) for v in zip(cd.HR,cd.CI_low,cd.CI_high)],'P value':cd.p.map(p3),'Status':cd.status})
d=base_doc('Supplementary Table S13. Proportional hazards, competing-risk, and time-varying-effect diagnostics.')
add_section_label(d,'A. Proportional hazards diagnostics'); add_table(d,phout,widths=[1.15,.95,1.05,1.05,.85,1.35,.65],font=6.8)
add_section_label(d,'B. Fine–Gray competing-risk sensitivity for cardiovascular mortality'); add_table(d,fgout,widths=[1.2,.65,.75,1.55,.75,.75,.75],font=6.8)
add_section_label(d,'C. CDAI time-segment sensitivity'); add_table(d,cdout,widths=[1.2,.7,1.0,.7,.65,1.45,.75,.7],font=6.8)
add_notes(d,'The proportional hazards diagnostic uses weighted Schoenfeld residuals from the fitted survey-weighted Cox model; it is an assumption diagnostic and is not fully design-adjusted. BH-FDR was applied separately by outcome across 14 score-specific tests. Fine–Gray estimates used survey linearization conditional on the estimated censoring weights, with the original WTDRD1/5 already incorporated into the finegray weights. The CDAI 0–5-year and >5-year models were triggered by the FDR-significant score-specific diagnostic and retain the frozen Model B covariates and primary-sample standardization.')
d.save(OUT/'Supplementary_Table_S13_PH_FineGray_Time_Varying.docx')

# S14 full additional sensitivities
s=pd.read_csv(RES/'ADDITIONAL_ASSOCIATION_SENSITIVITY.csv')
sout=pd.DataFrame({'Scenario':s.scenario,'Outcome':s.outcome.map(outmap),'Diet index':s['index'].map(index_label),'N':s.N.map(lambda x:f'{x:,}'),'Deaths':s.events.map(lambda x:f'{x:,}'),'HR (95% CI)':[ci(*v) for v in zip(s.HR,s.CI_low,s.CI_high)],'P value':s.p.map(p3),'FDR q':s.q_BH.map(p3),'Δβ vs primary':s.delta_beta_vs_primary.map(f3),'Same direction':s.direction_consistent.map(lambda x:'—' if pd.isna(x) else ('Yes' if bool(x) else 'No')),'Status':s.status})
d=base_doc('Supplementary Table S14. Additional Model B association sensitivity analyses.')
add_table(d,sout,widths=[1.75,1.05,.85,.52,.52,1.25,.55,.55,.70,.70,.62],font=5.7)
add_notes(d,'All models retained the frozen 14-index panel, outcome definitions, survey design, score directions, categorical CKM stage, and Model B covariates unless the time scale itself required omission of baseline age. Plausible reported energy intake was defined as 500–3500 kcal/day for women and 800–4200 kcal/day for men. Leave-one-cycle-out analyses retained cycle as a categorical covariate among the four remaining cycles. CVD models excluding NHANES 2005–2006 failed because sparse covariate cells produced infinite nuisance coefficients; the diet coefficients were not rescued by changing the prespecified model.')
d.save(OUT/'Supplementary_Table_S14_Additional_Association_Sensitivity.docx')

# S15 cycle and RCS
cy=pd.read_csv(RES/'FULL14_CYCLE_INTERACTION.csv')
cyout=pd.DataFrame({'Outcome':cy.outcome.map(outmap),'Diet index':cy['index'].map(index_label),'Diet × cycle P':cy.p_interaction.map(p3),'FDR q':cy.q_BH.map(p3),'Status':cy.status})
rc=pd.read_csv(RES/'TARGETED_RCS_SUMMARY.csv')
rcout=pd.DataFrame({'Outcome':rc.outcome.map(outmap),'Diet index':rc['index'].map(index_label),'N':rc.N.map(lambda x:f'{x:,}'),'Deaths':rc.events.map(lambda x:f'{x:,}'),'Reference':rc.reference.map(f3),'Knots':[', '.join(f'{v:.3f}' for v in vals) for vals in zip(rc.knot_1,rc.knot_2,rc.knot_3,rc.knot_4)],'Overall P':rc.overall_p.map(p3),'Nonlinear P':rc.nonlinear_p.map(p3),'Nonlinear FDR q':rc.nonlinear_q_BH.map(p3),'Selection basis':rc.selection_basis})
d=base_doc('Supplementary Table S15. Cross-cycle heterogeneity and targeted restricted cubic spline analyses.')
add_section_label(d,'A. Diet-index by NHANES-cycle interaction'); add_table(d,cyout,widths=[1.25,1.0,1.0,.75,.75],font=6.8)
add_section_label(d,'B. Targeted restricted cubic spline analyses'); add_table(d,rcout,widths=[1.05,.75,.55,.55,.68,1.65,.65,.75,.78,2.0],font=6.0)
add_notes(d,'Cycle interactions were tested as one prespecified family per outcome and adjusted by BH-FDR across 14 indices. Restricted cubic splines used four survey-weighted knots at the 5th, 35th, 65th, and 95th percentiles and the survey-weighted median as reference. Curves were restricted to the 1st–99th percentile range. RCS targets were limited to the frozen all-cause leading tier, the frozen CVD association tendency, and the prespecified KDR analysis; no thresholds were searched. Nonlinearity FDR was applied within outcome among the displayed curves.')
d.save(OUT/'Supplementary_Table_S15_Cycle_Interaction_and_RCS.docx')

for p in sorted(OUT.glob('*.docx')): print(p)
