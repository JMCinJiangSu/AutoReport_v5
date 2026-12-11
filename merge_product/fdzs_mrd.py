# -*- coding: utf-8 -*-
import copy
import json
import os

from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt
from docx.table import Table

from bin import getHRD, getMRD, getMSI, getQC, getRefence, getSampleInfo, getVar
from libs.rule import decimal_percen

# “肿瘤组织及ctDNA变异检测结果汇总”表标题（用于在 Word 中定位表格）
SNV_TABLE_CAPTION = "肿瘤组织及ctDNA变异检测结果汇总"
# 表格总宽（twips），与 gWESMRD_CustomEdition_FDZS 模板 tblGrid 总宽一致
TABLE_WIDTH = 10332
COL_GENE_WIDTH = 1350
COL_VARIANT_WIDTH = 4780
COL_TISSUE_WIDTH = 1600
CELL_MARGIN = 85


def get_data(jsonDict, outfile, report_name, config):
    data = {}
    data["mrd"] = getMRD.getMRD(jsonDict)
    data["sample"] = getSampleInfo.getSample(jsonDict)
    data["qc"], data["lib_quality_control"] = getQC.getJsonQC(jsonDict)
    data["var"], data["var_brca"], _ = getVar.getVar(jsonDict, config, report_name)
    data["msi"] = getMSI.getMSI(jsonDict, config)
    data["hrd"] = getHRD.getHRD(jsonDict, data["var"]["ec_type"]["BRCA1_level12"]+data["var"]["ec_type"]["BRCA2_level12"], config)
    data["refer"] = {}
    data["refer"]["fixed"] = getRefence.getfixed_refer(report_name, data["sample"]["tumor_list"], data["var"]["knb"], data["msi"], config)
    data["refer"]["dynamic"] = getRefence.getdynamic_refer(jsonDict, data["var"], data["msi"], data["hrd"], data["var_brca"])
    data["mrd_snv"] = process_merge_order(jsonDict, outfile)
    return data


def apply_mrd_date_alias(data):
    """
    模板“历次检测结果记录”表用 a.receive_date 取采集日期，
    而 json 里字段名是 blood_collection_date，这里按采血日期补齐，避免该列空白。
    """
    for item in ((data.get("mrd") or {}).get("mrd_list") or []):
        if not item.get("receive_date"):
            item["receive_date"] = item.get("blood_collection_date") or ""
    return data 


def process_merge_order(jsonDict, outfile=None):
    """
    处理报告 json 中 merge_order 内容，生成“肿瘤组织及ctDNA变异检测结果汇总”表数据。
    针对 MRD WES，只需要 SNV。

    返回：
        {
            "headers": ["基因", "检测变异", "组织丰度", "血检丰度\n2026-10-09", ...],
            "blood_dates": ["2026-10-09", ...],
            "rows": [["TP53", "NM_000546.6:exon8:c.844C>T:p.(R282W)", "29.93%", "-"], ...]
        }
    血检列按 blood_collection_date 升序排列，一次采血一列。

    两条展示口径：
    1. 只展示 MRD 定制面板内的变异。merge_order 的 table_data 是各样本变异取并集，
       组织 WES 的全量变异也在其中；面板清单取自各血检订单 json 的 snvindel，
       按“基因 + hgvs_c + hgvs_p”对齐过滤。
    2. 血检列按该次血检变异的 var_auto_result 输出：F（未通过自动判读）显示 "-"，
       T 才显示实际检出频率；取不到判读结果时按频率正常展示。
    """
    merge_order = jsonDict.get("merge_order") or {}
    snv_block = merge_order.get("snv") or {}
    # table_data 为每个变异一条记录，key 为 sample_id 的字段即该样本的突变频率
    table_data = snv_block.get("table_data") or []
    sample_list = snv_block.get("sample_id_list") or []
    if not table_data or not sample_list:
        return {"headers": ["基因", "检测变异", "组织丰度"], "blood_dates": [], "rows": []}

    # 组织样本：有且只能有一个
    tissue_sample = [item for item in sample_list if item.get("specimen_type") == "Tissue"]
    if len(tissue_sample) > 1:
        raise ValueError("样本中存在多个组织样本，请检查merge_order的sample_id_list内容")
    tissue_sample = tissue_sample[0] if tissue_sample else {}
    tissue_id = tissue_sample.get("sample_id")

    # 血检样本：按采血时间升序，同一天再按 sample_id 兜底，保证列顺序稳定
    blood_sample = [item for item in sample_list if item.get("specimen_type") == "Plasma"]
    blood_sample.sort(key=lambda x: (str(x.get("blood_collection_date") or ""), str(x.get("sample_id") or "")))

    # 表头：基因、检测变异、组织丰度 + 每次血检一列（列头两行：血检丰度 / 采血日期）
    headers = ["基因", "检测变异", "组织丰度"]
    blood_dates = []
    for sample in blood_sample:
        blood_collection_date = str(sample.get("blood_collection_date") or "").split(" ")[0]
        blood_dates.append(blood_collection_date)
        headers.append("血检丰度\n" + blood_collection_date if blood_collection_date else "血检丰度")

    # 面板变异清单：来自各血检订单 json 的 snvindel（MRD 定制面板全量变异），
    # 只展示清单内的变异，组织 WES 的其余变异不进报告
    panel_by_sample = collect_panel_variants(jsonDict, blood_sample, outfile)
    panel_keys = set()
    for records in panel_by_sample.values():
        panel_keys.update(records.keys())
    if panel_keys:
        panel_vars = [var for var in table_data if variant_key(var) in panel_keys]
    else:
        # 拿不到面板清单时不做过滤，避免整表被误清空
        panel_vars = table_data

    rows = []
    for var in panel_vars:
        var_data = var.get("data") or {}
        gene = var.get("gene_symbol") or "-"
        variant = ":".join([
            var_data.get("transcript_primary") or "-",
            var_data.get("gene_region") or "-",
            var.get("hgvs_c") or "-",
            var.get("hgvs_p") or "-",
        ])
        row = [gene, variant, format_freq(var.get(tissue_id) if tissue_id else None)]
        key = variant_key(var)
        for sample in blood_sample:
            sample_id = sample.get("sample_id")
            # 该次血检的判读记录（snvindel 中同一条变异），频率与判读结果都以它为准
            panel_record = (panel_by_sample.get(sample_id) or {}).get(key) or {}
            # 自动判读结果为 F（未通过）时不报频率，统一显示 "-"
            if get_auto_result(var, panel_record, sample_id) == "F":
                row.append("-")
            else:
                freq = panel_record.get("freq")
                row.append(format_freq(freq if freq not in (None, "") else var.get(sample_id)))
        rows.append(row)

    return {"headers": headers, "blood_dates": blood_dates, "rows": rows}


def variant_key(var):
    """
    变异的唯一标识：基因 + 编码区变异 + 氨基酸变异。
    snvindel 与 table_data 两侧都用这套字段，直接可用于对齐。
    """
    return (
        str(var.get("gene_symbol") or "").strip(),
        str(var.get("hgvs_c") or "").strip(),
        str(var.get("hgvs_p") or "").strip(),
    )


def collect_panel_variants(jsonDict, blood_sample, outfile=None):
    """
    收集各次血检的 MRD 定制面板变异清单，返回 {sample_id: {variant_key: record}}。

    面板清单的来源是各血检订单 json 的 snvindel：MRD 血浆测序只跑定制面板，
    snvindel 里就是面板全部变异（含未检出的），每条带 freq 与 var_auto_result。
    table_data 是各样本变异并集，不能用来判断面板归属。

    :param jsonDict: 当前报告 json，其 snvindel 属于 sample_info.sample_id 对应的血检
    :param blood_sample: merge_order.snv.sample_id_list 中的血浆样本
    :param outfile: 各订单 json 所在目录；提供时可为历史血检补齐面板清单
    """
    panels = {}

    def add_records(sample_id, records):
        if not sample_id or not records:
            return
        bucket = panels.setdefault(sample_id, {})
        for record in records:
            bucket.setdefault(variant_key(record), record)

    blood_ids = [sample.get("sample_id") for sample in blood_sample if sample.get("sample_id")]
    current_id = (jsonDict.get("sample_info") or {}).get("sample_id")
    current_snvindel = jsonDict.get("snvindel")
    if current_id in blood_ids and isinstance(current_snvindel, list):
        add_records(current_id, current_snvindel)

    if outfile:
        for sample in blood_sample:
            sample_id = sample.get("sample_id")
            order_code = sample.get("order_code")
            if not sample_id or not order_code or sample_id in panels:
                continue
            path = os.path.join(outfile, order_code + ".json")
            if not os.path.exists(path):
                continue
            try:
                with open(path, "r", encoding="utf-8") as sample_json:
                    sample_jsonDict = json.load(sample_json)
            except (OSError, ValueError):
                continue
            add_records(sample_id, sample_jsonDict.get("snvindel"))
    return panels


def get_auto_result(var, panel_record, sample_id):
    """
    取某个血检样本下该变异的自动判读结果（T/F），取不到返回 None。
    优先用该次血检 snvindel 记录里的 var_auto_result；
    snvindel 缺失时退回 table_data 中 data 记录（仅当其样本与该次血检一致）。
    """
    candidates = [(panel_record or {}).get("var_auto_result")]
    data = var.get("data") or {}
    if sample_id and data.get("sample_id") == sample_id:
        candidates.append(data.get("var_auto_result"))
    for value in candidates:
        if value is None:
            continue
        text = str(value).strip().upper()
        if not text:
            continue
        if text in ("F", "FALSE", "0", "N", "NO"):
            return "F"
        if text in ("T", "TRUE", "1", "Y", "YES"):
            return "T"
        return text
    return None


# 兼容旧函数名
process_merger_order = process_merge_order


def format_freq(value):
    """
    把 json 中的突变频率转成报告展示格式。
    未检出、空值、0 统一显示为 "-"，其余按百分比保留两位小数。
    """
    if value is None:
        return "-"
    text = str(value).strip()
    if text in ("", "-", "NA", "N/A", "nan", "None"):
        return "-"
    try:
        freq = float(text.replace("%", ""))
    except (TypeError, ValueError):
        return text
    if "%" in text:
        freq = freq / 100
    if freq == 0:
        return "-"
    return decimal_percen(freq)


def fill_snv_table(tpl, snv_data, caption=SNV_TABLE_CAPTION):
    """
    把 process_merge_order 的结果写入 Word 模板中的“肿瘤组织及ctDNA变异检测结果汇总”表：
    固定 3 列（基因/检测变异/组织丰度）+ 按血检次数动态增加的列，行数随变异数量增减。

    必须在 tpl.render(data) 之后、tpl.save() 之前调用。

    :param tpl: docxtpl.DocxTemplate 对象
    :param snv_data: process_merge_order 的返回值
    :param caption: 表格上方标题文字，用于定位表格
    :return: True 写入成功；False 未找到表格或无数据
    """
    if not snv_data or not snv_data.get("headers"):
        return False
    # 注意：docxtpl 0.20 的 get_docx() 在文档已渲染时会重新加载原始模板并清空渲染结果，
    # 这里必须直接取 tpl.docx（tpl.render 之后即为渲染后的文档），只有拿不到时才回退 get_docx()
    document = getattr(tpl, "docx", None)
    if document is None or not hasattr(document, "element"):
        document = tpl.get_docx() if hasattr(tpl, "get_docx") else tpl
    table = find_snv_table(document, caption)
    if table is None:
        return False

    headers = list(snv_data["headers"])
    blood_dates = snv_data.get("blood_dates") or []
    n_col = len(headers)
    # 血检次数多时列宽有限，列头日期简写为 MM-DD，完整日期见“历次检测结果记录”表
    if len(blood_dates) >= 5:
        for index, date in enumerate(blood_dates):
            if len(date) >= 10:
                headers[3 + index] = "血检丰度\n" + date[5:]
    # 无变异时保留一行占位，避免出现只有表头的空表
    rows = snv_data.get("rows") or [["-"] * n_col]
    widths = column_widths(len(blood_dates))

    resize_table(table, n_col, widths)
    rebuild_rows(table, len(rows))
    style_table(table, n_col)
    set_cell_margins(table)
    if len(blood_dates) >= 5:
        set_header_font_size(table, 7)
    elif len(blood_dates) >= 3:
        set_header_font_size(table, 7.5)

    for index, text in enumerate(headers):
        write_cell(table.rows[0].cells[index], text)
    for row_index, row in enumerate(rows, start=1):
        values = list(row) + ["-"] * (n_col - len(row))
        cells = table.rows[row_index].cells
        for col_index in range(n_col):
            write_cell(cells[col_index], values[col_index])
    # 基因名称统一用斜体
    set_gene_italic(table)
    return True


def set_gene_italic(table):
    """数据行第 1 列（基因名称）设为斜体，表头保持不变。"""
    for row in table.rows[1:]:
        for paragraph in row.cells[0].paragraphs:
            for run in paragraph.runs:
                run.font.italic = True
                # 复杂文种需要 w:iCs 才生效，按 schema 顺序插在 w:i 之后
                r_pr = run._r.rPr
                italic = r_pr.find(qn("w:i"))
                if italic is not None and r_pr.find(qn("w:iCs")) is None:
                    italic_cs = OxmlElement("w:iCs")
                    italic.addnext(italic_cs)


def find_snv_table(doc, caption=SNV_TABLE_CAPTION):
    """按标题文字定位表格：取标题段落之后的第一张表；找不到时按表头文字兜底。"""
    body = doc.element.body
    found_title = False
    for child in body.iterchildren():
        if child.tag == qn("w:p"):
            text = "".join(node.text or "" for node in child.iter(qn("w:t")))
            if caption in text:
                found_title = True
        elif child.tag == qn("w:tbl") and found_title:
            return Table(child, doc)
    for table in doc.tables:
        if not table.rows:
            continue
        head = [cell.text.strip() for cell in table.rows[0].cells]
        if len(head) >= 3 and head[0] == "基因" and head[1] == "检测变异" and head[2] == "组织丰度":
            return table
    return None


def column_widths(n_blood):
    """按血检次数分配列宽：血检列越多，检测变异列越窄，保证整表不超出版心。"""
    if n_blood <= 0:
        return [COL_GENE_WIDTH, TABLE_WIDTH - COL_GENE_WIDTH - COL_TISSUE_WIDTH, COL_TISSUE_WIDTH]
    variant_width = max(COL_VARIANT_WIDTH - (n_blood - 1) * 400, 2400)
    blood_width = (TABLE_WIDTH - COL_GENE_WIDTH - COL_TISSUE_WIDTH - variant_width) / n_blood
    return [COL_GENE_WIDTH, variant_width, COL_TISSUE_WIDTH] + [blood_width] * n_blood


def set_cell_margins(table, left=CELL_MARGIN, right=CELL_MARGIN):
    """收窄单元格左右内边距，给血检列留出放完整日期的宽度。"""
    tbl_pr = table._tbl.tblPr
    old = tbl_pr.find(qn("w:tblCellMar"))
    if old is not None:
        tbl_pr.remove(old)
    margins = OxmlElement("w:tblCellMar")
    for side, width in (("top", 0), ("left", left), ("bottom", 0), ("right", right)):
        element = OxmlElement("w:%s" % side)
        element.set(qn("w:w"), str(width))
        element.set(qn("w:type"), "dxa")
        margins.append(element)
    look = tbl_pr.find(qn("w:tblLook"))
    if look is not None:
        look.addprevious(margins)
    else:
        tbl_pr.append(margins)


def set_header_font_size(table, size_pt):
    """血检次数较多时缩小表头字号，避免日期被折成两行。"""
    for cell in table.rows[0].cells:
        for paragraph in cell.paragraphs:
            for run in paragraph.runs:
                run.font.size = Pt(size_pt)


def resize_table(table, n_col, widths):
    """把表格调整为 n_col 列：增删 tblGrid/gridCol，所有行同步增删单元格，并写入列宽。"""
    tbl = table._tbl
    grid = tbl.tblGrid
    grid_cols = grid.findall(qn("w:gridCol"))
    while len(grid_cols) > n_col:
        grid.remove(grid_cols[-1])
        grid_cols = grid.findall(qn("w:gridCol"))
    while len(grid_cols) < n_col:
        grid_cols[-1].addnext(copy.deepcopy(grid_cols[-1]))
        grid_cols = grid.findall(qn("w:gridCol"))
    for grid_col, width in zip(grid_cols, widths):
        grid_col.set(qn("w:w"), str(int(width)))

    # 模板里表格宽度是百分比（3973 pct），列多时会被按比例压缩，这里统一改成按 twips 的整版心宽度
    tbl_pr = tbl.tblPr
    tbl_w = tbl_pr.find(qn("w:tblW"))
    if tbl_w is None:
        tbl_w = OxmlElement("w:tblW")
        tbl_pr.append(tbl_w)
    tbl_w.set(qn("w:w"), str(int(sum(widths))))
    tbl_w.set(qn("w:type"), "dxa")

    for tr in tbl.findall(qn("w:tr")):
        cells = tr.findall(qn("w:tc"))
        while len(cells) > n_col:
            tr.remove(cells[-1])
            cells = tr.findall(qn("w:tc"))
        while len(cells) < n_col:
            cells[-1].addnext(copy.deepcopy(cells[-1]))
            cells = tr.findall(qn("w:tc"))
        for cell, width in zip(cells, widths):
            tc_pr = cell.find(qn("w:tcPr"))
            if tc_pr is None:
                continue
            tc_w = tc_pr.find(qn("w:tcW"))
            if tc_w is None:
                tc_w = OxmlElement("w:tcW")
                tc_pr.insert(0, tc_w)
            tc_w.set(qn("w:w"), str(int(width)))
            tc_w.set(qn("w:type"), "dxa")


def rebuild_rows(table, n_rows):
    """以模板第 2 行为样式样板，重建 n_rows 行数据行（第 1 行为表头，保留）。"""
    rows = table._tbl.findall(qn("w:tr"))
    if len(rows) < 2:
        return
    template_row = copy.deepcopy(rows[1])
    for row in rows[1:]:
        table._tbl.remove(row)
    for _ in range(n_rows):
        table._tbl.append(copy.deepcopy(template_row))


def style_table(table, n_col):
    """表头行跨页重复、行不跨页拆分，并统一表头/数据区边框。"""
    rows = table._tbl.findall(qn("w:tr"))
    if not rows:
        return
    for row in rows:
        tr_pr = row.find(qn("w:trPr"))
        if tr_pr is None:
            tr_pr = OxmlElement("w:trPr")
            row.insert(0, tr_pr)
        if tr_pr.find(qn("w:cantSplit")) is None:
            cant_split = OxmlElement("w:cantSplit")
            height = tr_pr.find(qn("w:trHeight"))
            if height is not None:
                height.addprevious(cant_split)
            else:
                tr_pr.insert(0, cant_split)

    header_tr = rows[0]
    tr_pr = header_tr.find(qn("w:trPr"))
    if tr_pr.find(qn("w:tblHeader")) is None:
        tbl_header = OxmlElement("w:tblHeader")
        height = tr_pr.find(qn("w:trHeight"))
        if height is not None:
            height.addnext(tbl_header)
        else:
            tr_pr.append(tbl_header)

    for index, cell in enumerate(header_tr.findall(qn("w:tc"))):
        set_header_borders(cell, index == n_col - 1)
    for row in rows[1:]:
        for cell in row.findall(qn("w:tc")):
            strip_borders(cell)


def set_header_borders(cell, is_last):
    """表头单元格：上下框线保留，纵向框线除最后一列外设为白色，和模板深色表头一致。"""
    tc_pr = cell.find(qn("w:tcPr"))
    if tc_pr is None:
        return
    old = tc_pr.find(qn("w:tcBorders"))
    if old is not None:
        tc_pr.remove(old)
    borders = OxmlElement("w:tcBorders")
    for side, color in (("top", "auto"), ("left", None), ("bottom", "auto"), ("right", "auto" if is_last else "FFFFFF")):
        border = OxmlElement("w:%s" % side)
        if color is None:
            border.set(qn("w:val"), "nil")
        else:
            border.set(qn("w:val"), "single")
            border.set(qn("w:sz"), "4")
            border.set(qn("w:space"), "0")
            border.set(qn("w:color"), color)
        borders.append(border)
    tc_w = tc_pr.find(qn("w:tcW"))
    if tc_w is not None:
        tc_w.addnext(borders)
    else:
        tc_pr.insert(0, borders)


def strip_borders(cell):
    """数据单元格去掉单独设置的框线，统一走表格级 tblBorders，避免增删列后框线错乱。"""
    tc_pr = cell.find(qn("w:tcPr"))
    if tc_pr is None:
        return
    old = tc_pr.find(qn("w:tcBorders"))
    if old is not None:
        tc_pr.remove(old)


def write_cell(cell, text):
    """按单元格原有字体/字号写入文本，支持 "\\n" 换行（保留原段落格式）。"""
    lines = str(text).split("\n")
    paragraphs = cell.paragraphs
    while len(paragraphs) < len(lines):
        new_paragraph = cell.add_paragraph()
        if paragraphs[0]._p.pPr is not None:
            new_paragraph._p.insert(0, copy.deepcopy(paragraphs[0]._p.pPr))
        paragraphs = cell.paragraphs
    while len(paragraphs) > len(lines):
        paragraph = paragraphs[-1]._p
        paragraph.getparent().remove(paragraph)
        paragraphs = cell.paragraphs

    for paragraph, line in zip(paragraphs, lines):
        runs = paragraph.runs
        if runs:
            for run in runs[1:]:
                run._r.getparent().remove(run._r)
            runs[0].text = line
        else:
            paragraph.add_run(line)
