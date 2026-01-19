""" Script that scrapes the STCRDab website for metadata for a given pdb id. Vibe-coded but thoroughly checked code."""

import requests
from bs4 import BeautifulSoup
from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.support import expected_conditions as EC
import time
import json
import argparse

parser = argparse.ArgumentParser()
parser.add_argument("--pdb_id", type=str, required=True, help="PDB ID")
parser.add_argument("--output_dir", type=str, default=".", help="Output directory for JSON file")

def get_metadata(pdb_id):
    url = f"https://opig.stats.ox.ac.uk/webapps/stcrdab-stcrpred/StrViewer?pdb={pdb_id}"
    
    # Set up headless browser
    options = webdriver.ChromeOptions()
    options.add_argument('--headless')
    driver = webdriver.Chrome(options=options)
    
    driver.get(url)
    
    # Wait for page to load
    WebDriverWait(driver, 10).until(
        EC.presence_of_element_located((By.TAG_NAME, "body"))
    )
    
    # Find and click all expand buttons/links
    # Common patterns: buttons with "expand", "show more", collapse classes
    expand_elements = driver.find_elements(By.XPATH, 
        "//*[contains(@class, 'collapse') or contains(@class, 'expand') or contains(text(), 'Show')]")
    
    for element in expand_elements:
        try:
            element.click()
            time.sleep(0.1)  # Small delay for animation
        except:
            pass
    
    # Get the fully expanded HTML
    html = driver.page_source
    driver.quit()
    
    soup = BeautifulSoup(html, 'html.parser')
    return soup


def parse_numbered_sequence(chain_row):
    """Parse the numbered sequence with alternating position/residue rows."""
    # Find the nested table with the numbered sequence
    nested_table = chain_row.find('table', class_='table')
    if not nested_table:
        return {}
    
    rows = nested_table.find_all('tr')
    numbered_sequence = {}
    
    # Process alternating rows (position, residue, position, residue, ...)
    for i in range(0, len(rows), 2):
        if i + 1 < len(rows):
            position_row = rows[i]
            residue_row = rows[i + 1]
            
            positions = [td.get_text(strip=True) for td in position_row.find_all('td')]
            residues = [td.get_text(strip=True) for td in residue_row.find_all('td')]
            
            # Pair up positions with residues
            for pos, res in zip(positions, residues):
                numbered_sequence[pos] = res
    
    return numbered_sequence


def parse_details_table(tcr_section, heading_text):
    """Parse a generic details table with Item/Info columns."""
    heading = tcr_section.find('b', string=heading_text)
    if not heading:
        return {}
    
    # Find the next table after the heading
    table = heading.find_next('table')
    if not table:
        return {}
    
    details = {}
    rows = table.find('tbody').find_all('tr') if table.find('tbody') else table.find_all('tr')
    
    for row in rows:
        cells = row.find_all('td')
        if len(cells) >= 2:
            item = cells[0].get_text(strip=True)
            info = cells[1].get_text(strip=True)
            # Convert keys to snake_case for easier access
            key = item.lower().replace(' ', '_')
            details[key] = info
    
    return details


def parse_cdr_sequences(soup, tcr_section):
    """Parse CDR sequences table."""
    # Find the CDR sequences table within the TCR section
    cdr_heading = tcr_section.find('b', string='CDR Sequences:')
    if not cdr_heading:
        return []
    
    cdr_table = cdr_heading.find_next('table')
    if not cdr_table:
        return []
    
    cdrs = []
    rows = cdr_table.find('tbody').find_all('tr')[1:]  # Skip header row
    
    for row in rows:
        cells = row.find_all('td')
        if len(cells) >= 4:
            loop_name = cells[0].get_text(strip=True)
            sequence = cells[1].get_text(strip=True)
            canonical_form = cells[2].get_text(strip=True)
            cdr_length = cells[3].get_text(strip=True)
            
            cdrs.append({
                'loop': loop_name,
                'sequence': sequence,
                'canonical_form': canonical_form,
                'length': int(cdr_length) if cdr_length.isdigit() else cdr_length
            })
    
    return cdrs


def parse_numbered_sequences(soup, tcr_section):
    """Parse all numbered sequences for a TCR."""
    # Find the numbered sequence table
    numbered_heading = tcr_section.find('b', string='Numbered sequence')
    if not numbered_heading:
        return []
    
    numbered_table = numbered_heading.find_next('table')
    if not numbered_table:
        return []
    
    chains = []
    rows = numbered_table.find('tbody').find_all('tr', recursive=False)[1:]  # Skip header
    
    for row in rows:
        cells = row.find_all('td', recursive=False)
        if len(cells) >= 3:
            chain_type = cells[0].get_text(strip=True)
            chain_id = cells[1].get_text(strip=True)
            
            # Parse the numbered sequence
            numbered_sequence = parse_numbered_sequence(cells[3] if len(cells) > 3 else cells[2])
            
            chains.append({
                'chain_type': chain_type,
                'chain_id': chain_id,
                'numbered_sequence': numbered_sequence
            })
    
    return chains


def parse_structure_information(soup):
    """Parse the Structure information section."""
    # Look for Structure information section by id
    str_info_section = soup.find('section', id='str_info')
    if not str_info_section:
        return {}
    
    # Find the table within this section
    table = str_info_section.find('table')
    if not table:
        return {}
    
    structure_info = {}
    rows = table.find('tbody').find_all('tr') if table.find('tbody') else table.find_all('tr')
    
    # Skip the header row if present
    for row in rows:
        cells = row.find_all('td')
        if len(cells) >= 2:
            # Extract text from td cells (the first cell may have a <b> tag)
            item_cell = cells[0]
            item = item_cell.get_text(strip=True)
            info = cells[1].get_text(strip=True)
            # Convert keys to snake_case for easier access
            key = item.lower().replace(' ', '_')
            structure_info[key] = info
    
    return structure_info


def extract_tcr_data(pdb_id):
    """Extract all TCR data from STCRDab."""
    soup = get_metadata(pdb_id)
    
    # Extract structure information (at the page level)
    structure_info = parse_structure_information(soup)
    
    # Find the TCR_info section
    tcr_section = soup.find('section', id='TCR_info')
    tcr_pairs = []
    
    if tcr_section:
        # Find all accordion items (each represents a TCR pair)
        accordion_items = tcr_section.find_all('div', class_='accordion-group')
        
        for idx, item in enumerate(accordion_items):
            tcr_info = {
                'tcr_id': idx + 1,
                'tcr_details': parse_details_table(item, 'TCR Details:'),
                'antigen_details': parse_details_table(item, 'Antigen Details:'),
                'mhc_details': parse_details_table(item, 'MHC details:'),
                'cdr_sequences': parse_cdr_sequences(soup, item),
                'chains': parse_numbered_sequences(soup, item)
            }
            tcr_pairs.append(tcr_info) 
    
    # Return complete data structure
    return {
        'pdb_id': pdb_id,
        'structure_information': structure_info,
        'tcr_pairs': tcr_pairs
    }


if __name__ == "__main__":
    import os
    
    args = parser.parse_args()
    data = extract_tcr_data(args.pdb_id)
    
    # Save to JSON file
    output_path = os.path.join(args.output_dir, f"{args.pdb_id}.json")
    with open(output_path, 'w') as f:
        json.dump(data, f, indent=2)
    
    print(f"Data saved to: {output_path}\n")
    
    # Print summary
    print(f"=== Structure Information ===")
    if data['structure_information']:
        for key, value in data['structure_information'].items():
            print(f"  {key}: {value}")
    
    print(f"\n=== TCR Pairs ===")
    print(f"Found {len(data['tcr_pairs'])} TCR pair(s) in {args.pdb_id}\n")
    
    for tcr in data['tcr_pairs']:
        print(f"=== TCR {tcr['tcr_id']} ===")
        
        # TCR Details
        if tcr['tcr_details']:
            print(f"\nTCR Details:")
            for key, value in tcr['tcr_details'].items():
                print(f"  {key}: {value}")
        
        # Antigen Details
        if tcr['antigen_details']:
            print(f"\nAntigen Details:")
            for key, value in tcr['antigen_details'].items():
                print(f"  {key}: {value}")
        
        # MHC Details
        if tcr['mhc_details']:
            print(f"\nMHC Details:")
            for key, value in tcr['mhc_details'].items():
                print(f"  {key}: {value}")
        
        # CDR Sequences
        print(f"\nCDR Sequences:")
        for cdr in tcr['cdr_sequences']:
            print(f"  {cdr['loop']}: {cdr['sequence']} (length: {cdr['length']})")
        
        # Chains
        print(f"\nChains:")
        for chain in tcr['chains']:
            print(f"  Chain {chain['chain_id']} ({chain['chain_type']}): {len(chain['numbered_sequence'])} positions")
            # Show first few positions as example
            positions = list(chain['numbered_sequence'].items())[:5]
            for pos, res in positions:
                print(f"    {pos}: {res}")
            if len(chain['numbered_sequence']) > 5:
                print(f"    ... ({len(chain['numbered_sequence']) - 5} more positions)")
        print()