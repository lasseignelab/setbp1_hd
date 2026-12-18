# pylint: disable=import-error
# Script for accessing DailyMed API for safety data
# Outputs are NOT reproducible: see Zenodo for version used in original study
import requests
import csv
import time
import os
import argparse
from bs4 import BeautifulSoup

# DailyMed base API URL
DAILYMED_BASE = "https://dailymed.nlm.nih.gov/dailymed/services/v2/"


# Helper function for XML text parsing
def clean_xml_text(element):
    if element is None:
        return "Not found"
    return " ".join(element.get_text(separator=" ").split()).strip()


def blank_row(drug_name, status):
    """A row for a drug DailyMed could not describe.

    DailyMed indexes US drug product labels only, so a compound can be a
    perfectly good candidate and still have no SPL: investigational agents
    (staurosporine, canertinib), drugs approved outside the US (etoricoxib),
    and supplements (trehalose) all come back empty. Earlier versions
    returned None here, which dropped the drug from the output file with no
    record that it had been looked up at all. Emit the row either way and
    carry the reason in Status, so a missing label is visible downstream
    instead of looking like a drug that was never a candidate.
    """
    return {
        "Name": drug_name,
        "ID": "",
        "Status": status,
        "BBW": "",
        "Pediatric": "",
        "Pregnancy": "",
        "Lact": "",
        "Ph kin": "",
        "BBB": "",
    }


def get_drug_data(drug_name):
    print(f"Fetching data for: {drug_name}...")

    # 1. Search for Set ID (Corrected key: 'setid')
    search_url = f"{DAILYMED_BASE}spls.json?drug_name={drug_name}"
    try:
        response = requests.get(search_url, timeout=20)
        search_data = response.json()

        if not search_data.get("data"):
            print(f"No results found for {drug_name}")
            return blank_row(drug_name, "no_dailymed_label")
        set_id = search_data["data"][0]["setid"]
    except Exception as e:
        print(f"Error finding {drug_name}: {e}")
        return blank_row(drug_name, f"search_error: {e}")

    # 2. Fetch the Full SPL XML
    xml_url = f"{DAILYMED_BASE}spls/{set_id}.xml"
    try:
        xml_response = requests.get(xml_url, timeout=20)
        if xml_response.status_code != 200:
            print(f"    [!] XML API returned status {xml_response.status_code}")
            row = blank_row(drug_name, f"xml_status_{xml_response.status_code}")
            row["ID"] = set_id
            return row

        # Parse as XML
        soup = BeautifulSoup(xml_response.content, "xml")
    except Exception as e:
        print(f"    [!] XML Fetch/Parse Error: {e}")
        row = blank_row(drug_name, f"xml_error: {e}")
        row["ID"] = set_id
        return row

    drug_info = {
        "Name": drug_name,
        "ID": set_id,
        "Status": "ok",
        "BBW": "Not found",
        "Pediatric": "Not found",
        "Pregnancy": "Not found",
        "Lact": "Not found",
        "Ph kin": "Not found",
        "BBB": "Not explicitly detailed",
    }

    # 3. Find all <section> tags in the SPL
    sections = soup.find_all("section")
    for section in sections:
        # Check the <title> tag inside the section
        title_tag = section.find("title")
        if not title_tag:
            continue

        title_text = title_tag.get_text().upper()

        # Determine which column this section belongs to
        target_key = None
        if "WARNING" in title_text and "BOX" in title_text:
            target_key = "BBW"
        elif "PEDIATRIC" in title_text:
            target_key = "Pediatric"
        elif "PREGNANCY" in title_text:
            target_key = "Pregnancy"
        elif "LACTATION" in title_text or "NURSING MOTHERS" in title_text:
            target_key = "Lact"
        elif "PHARMACOKINETICS" in title_text or "CLINICAL PHARMACOLOGY" in title_text:
            target_key = "Ph kin"

        if target_key:
            # Extract the <text> block which contains the clinical content
            text_block = section.find("text")
            content = clean_xml_text(text_block)
            drug_info[target_key] = content

            # BBB Logic specifically for the Pharmacology sections
            if target_key == "Pharmacokinetics":
                bbb_keywords = [
                    "blood-brain barrier",
                    "crosses the bbb",
                    "cerebrospinal fluid",
                    "cns penetration",
                ]
                lower_text = content.lower()
                for phrase in bbb_keywords:
                    if phrase in lower_text:
                        idx = lower_text.find(phrase)
                        start_idx = max(0, idx - 50)
                        end_idx = idx + 250
                        drug_info["BBB"] = content[start_idx:end_idx] + "..."

                        break

    return drug_info


def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(
        description="Extract medication safety data from DailyMed."
    )
    parser.add_argument(
        "-i",
        "--input_csv",
        help="Path to CSV file with drug names for querying in second column",
        required=True,
    )
    parser.add_argument(
        "-o", "--output_dir", help="Directory to save the CSV file", default="."
    )
    args = parser.parse_args()

    # Parse input CSV. The input (brain_drugs_filtered.csv) carries one row
    # per drug x cell line, so the same name repeats; query each name once.
    drug_list = []
    seen = set()
    try:
        with open(args.input_csv, mode="r", encoding="utf-8") as infile:
            reader = csv.reader(infile)
            next(reader, None)  # header row: its second field is a column name
            for row in reader:
                if len(row) >= 2:
                    drug_name = row[1].strip().strip('"')
                    if drug_name and drug_name not in seen:
                        seen.add(drug_name)
                        drug_list.append(drug_name)
    except Exception as e:
        print(f"Error reading input CSV: {e}")
        return

    print(f"Loaded {len(drug_list)} distinct drugs for processing.")

    # Create output directory
    if not os.path.exists(args.output_dir):
        print(f"Creating directory: {args.output_dir}")
        os.makedirs(args.output_dir)

    output_path = os.path.join(args.output_dir, "drug_safety_data.csv")

    fieldname = [
        "Name",
        "ID",
        "Status",
        "BBW",
        "Pediatric",
        "Pregnancy",
        "Lact",
        "Ph kin",
        "BBB",
    ]

    # Every input drug gets a row, whether or not DailyMed has a label for
    # it. This script annotates candidates; it is not a screen and must not
    # silently drop them.
    status_counts = {}
    with open(output_path, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldname)
        writer.writeheader()
        for drug in drug_list:
            data = get_drug_data(drug)
            writer.writerow(data)
            key = data["Status"].split(":")[0]
            status_counts[key] = status_counts.get(key, 0) + 1
            print(f"    [+] {drug}: {data['Status']}")
            time.sleep(1.5)

    print(f"\nRows written: {len(drug_list)}")
    for key in sorted(status_counts):
        print(f"  {key}: {status_counts[key]}")

    absolute_path = os.path.abspath(output_path)
    print(f"\nFULL SYSTEM PATH: {absolute_path}")
    print(f"\nYou've got drugs! Data saved to: {output_path}")


if __name__ == "__main__":
    main()
