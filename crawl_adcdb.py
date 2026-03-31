import os
import re
import json
import requests
from bs4 import BeautifulSoup
from urllib.parse import urljoin

BASE = "https://adcdb.idrblab.net"
SEARCH_URL = "https://adcdb.idrblab.net/search/result/abt?search_api_fulltext=HER2"
OUTPUT_DIR = "output"

HEADERS = {
    "User-Agent": "Mozilla/5.0"
}


def clean_text(text: str) -> str:
    if not text:
        return ""
    text = text.replace("Click to Show/Hide", "").strip()
    text = " ".join(text.split())
    return text


def safe_filename(name: str) -> str:
    return re.sub(r'[\\/:*?"<>|]+', "_", name)


def get_antigen_links(search_url: str) -> list[str]:
    res = requests.get(search_url, headers=HEADERS, timeout=30)
    res.raise_for_status()

    soup = BeautifulSoup(res.text, "html.parser")

    antigen_links = []
    seen = set()

    for a in soup.find_all("a"):
        text = clean_text(a.get_text(" ", strip=True))
        href = a.get("href")

        if text == "Antigen Info" and href:
            full_url = urljoin(BASE, href)
            if full_url not in seen:
                seen.add(full_url)
                antigen_links.append(full_url)

    return antigen_links


def parse_table_rows(table) -> list[list[str]]:
    parsed_rows = []

    for row in table.find_all("tr"):
        cells = row.find_all(["th", "td"])
        values = [clean_text(c.get_text(" ", strip=True)) for c in cells]
        if values:
            parsed_rows.append(values)

    return parsed_rows


def get_table_title(table, parsed_rows):
    # 항원 일반 정보 테이블 제목
    if parsed_rows and all(len(row) == 2 for row in parsed_rows):
        if parsed_rows[0][0] == "Antigen ID":
            for tag_name in ["span", "div", "h2"]:
                prev = table.find_previous(tag_name)
                steps = 0
                while prev and steps < 20:
                    text = clean_text(prev.get_text(" ", strip=True))
                    if text == "General Information of This Antigen":
                        return text
                    prev = prev.find_previous(tag_name)
                    steps += 1

            return "General Information of This Antigen"

    return None


def get_adc_section_meta(table):
    """
    ADC section의 제목과 Antibody Info 링크를 추출
    """
    title_tag = table.find_previous("b")
    section_title = clean_text(title_tag.get_text(" ", strip=True)) if title_tag else None

    antibody_info_url = None
    for a in table.find_all_previous("a", limit=20):
        text = clean_text(a.get_text(" ", strip=True))
        href = a.get("href")
        if text == "Antibody Info" and href:
            antibody_info_url = urljoin(BASE, href)
            break

    return {
        "section_title": section_title,
        "antibody_info_url": antibody_info_url
    }


def parse_antibody_page(detail_url: str) -> dict:
    """
    항체 상세 페이지 파싱
    """
    res = requests.get(detail_url, headers=HEADERS, timeout=30)
    res.raise_for_status()

    soup = BeautifulSoup(res.text, "html.parser")
    tables = soup.find_all("table")

    basic_info = {}
    linked_info = {}
    sequence_info = {}

    if not tables:
        return {
            "source_url": detail_url,
            "basic_info": basic_info,
            "linked_info": linked_info,
            "sequence_info": sequence_info
        }

    rows = parse_table_rows(tables[0])

    checkcnt = 1
    for row in rows:
        print(f"[{checkcnt}/{len(rows)}] 처리 중: {detail_url}")
        # 일반 2열 정보
        if len(row) == 2:
            key, value = row

            if key == "Synonyms":
                basic_info[key] = [x.strip() for x in value.split(";") if x.strip()]
            elif key == "Indication":
                basic_info[key] = [x.strip() for x in value.split(";") if x.strip()]
            elif "Sequence" in key or "Domain" in key or "CDR" in key or "Hinge Region" in key:
                sequence_info[key] = value.replace(" ", "")
            else:
                basic_info[key] = value

        # 3열 특수 정보
        elif len(row) == 3:
            key, value, extra = row
            linked_info[key] = {
                "value": value,
                "link_label": extra
            }

        # 압축된 sequence block
        elif len(row) > 3 and row[0] == "the Sequence Information of This Antibody":
            seq_items = row[1:]
            for i in range(0, len(seq_items) - 1, 2):
                sub_key = seq_items[i]
                sub_val = seq_items[i + 1]
                sequence_info[sub_key] = sub_val.replace(" ", "")

        checkcnt=checkcnt+1

    return {
        "source_url": detail_url,
        "basic_info": basic_info,
        "linked_info": linked_info,
        "sequence_info": sequence_info
    }


def parse_antigen_page(detail_url: str) -> dict:
    res = requests.get(detail_url, headers=HEADERS, timeout=30)
    res.raise_for_status()

    soup = BeautifulSoup(res.text, "html.parser")
    tables = soup.find_all("table")

    general_info_title = None
    antigen_info = {}
    adc_sections = []

    adc_header = ['ADC Info', 'ADC Name', 'Payload', 'Target', 'Linker', 'Ref']

    for table in tables:
        parsed_rows = parse_table_rows(table)

        if not parsed_rows:
            continue

        # -------------------------
        # TABLE 1 형태
        # -------------------------
        is_two_col = all(len(row) == 2 for row in parsed_rows)
        if is_two_col and parsed_rows[0][0] == "Antigen ID":
            general_info_title = get_table_title(table, parsed_rows)

            for key, value in parsed_rows:
                if key == "Sequence":
                    value = value.replace(" ", "")
                elif key == "Synonym":
                    value = [x.strip() for x in value.split(";") if x.strip()]

                antigen_info[key] = value
            continue

        # -------------------------
        # ADC 테이블 형태
        # -------------------------
        if parsed_rows[0] == adc_header:
            meta = get_adc_section_meta(table)

            adc_rows = []
            for row in parsed_rows[1:]:
                if len(row) != 6:
                    continue

                adc_rows.append({
                    "ADC Name": row[1],
                    "Payload": row[2],
                    "Target": row[3],
                    "Linker": row[4],
                    "Ref": row[5]
                })

            antibody_info = {}
            if meta["antibody_info_url"]:
                try:
                    antibody_info = parse_antibody_page(meta["antibody_info_url"])
                except Exception as e:
                    antibody_info = {"_error": str(e)}

            adc_sections.append({
                "section_title": meta["section_title"],
                "antibody_info_url": meta["antibody_info_url"],
                "antibody_info": antibody_info,
                "adc_rows": adc_rows
            })

    return {
        "source_url": detail_url,
        "general_info_title": general_info_title,
        "antigen_info": antigen_info,
        "adc_sections": adc_sections
    }


def save_one_antigen_json(data: dict, output_dir: str):
    antigen_info = data.get("antigen_info", {})
    antigen_id = antigen_info.get("Antigen ID", "").strip()
    antigen_name = antigen_info.get("Antigen Name", "").strip()

    if antigen_id:
        filename = safe_filename(antigen_id) + ".json"
    elif antigen_name:
        filename = safe_filename(antigen_name) + ".json"
    else:
        filename = "unknown_antigen.json"

    path = os.path.join(output_dir, filename)

    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)

    return path


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("[1] 항원 링크 수집 중...")
    antigen_links = get_antigen_links(SEARCH_URL)
    print(f"총 {len(antigen_links)}개 링크 발견")

    saved_files = []
    failed_links = []

    for idx, link in enumerate(antigen_links, 1):
        try:
            print(f"[{idx}/{len(antigen_links)}] 처리 중: {link}")
            data = parse_antigen_page(link)
            saved_path = save_one_antigen_json(data, OUTPUT_DIR)
            saved_files.append(saved_path)

            antigen_id = data.get("antigen_info", {}).get("Antigen ID", "UNKNOWN")
            section_count = len(data.get("adc_sections", []))
            print(f"  -> 저장 완료: {saved_path} (Antigen ID={antigen_id}, ADC section 수={section_count})")

        except Exception as e:
            print(f"  -> 실패: {link}")
            print(f"     오류: {e}")
            failed_links.append({
                "url": link,
                "error": str(e)
            })

    summary = {
        "search_url": SEARCH_URL,
        "total_links": len(antigen_links),
        "saved_count": len(saved_files),
        "failed_count": len(failed_links),
        "saved_files": saved_files,
        "failed_links": failed_links
    }

    summary_path = os.path.join(OUTPUT_DIR, "_summary.json")
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print("\n[완료]")
    print(f"저장 파일 수: {len(saved_files)}")
    print(f"실패 수: {len(failed_links)}")
    print(f"요약 파일: {summary_path}")


if __name__ == "__main__":
    main()