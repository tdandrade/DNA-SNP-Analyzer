#!/usr/bin/env python3
"""
DNA SNP Analyzer - Parse genetic data and check against known variants
Supports multiple formats with automatic detection
Uses OpenSNP and ClinVar databases for variant information

Created by Tiago Andrade - 2026
"""

import re
import json
import gzip
import sqlite3
import requests
import warnings
import time
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from dataclasses import dataclass
from enum import Enum

# Suppress SSL warnings when using --no-ssl-verify
from urllib3.exceptions import InsecureRequestWarning
warnings.filterwarnings('ignore', category=InsecureRequestWarning)

class FileFormat(Enum):
    """Supported DNA file formats"""
    TWENTYTHREE_ANDME = "23andMe"
    ANCESTRY_DNA = "AncestryDNA"
    MY_HERITAGE = "MyHeritage"
    FAMILY_TREE_DNA = "FamilyTreeDNA"
    LIVING_DNA = "LivingDNA"
    VCF = "VCF (Variant Call Format)"
    FASTQ = "FASTQ"
    FASTA = "FASTA"
    SAM = "SAM (Sequence Alignment/Map)"
    BAM = "BAM (Binary Alignment/Map)"
    GFF = "GFF/GTF (Gene Feature Format)"
    BED = "BED (Browser Extensible Data)"
    GENERIC_TSV = "Generic Tab-Separated"
    UNKNOWN = "Unknown Format"

class Genotype(Enum):
    """Standard genotype representations"""
    HOMOZYGOUS_REF = "homozygous reference"
    HETEROZYGOUS = "heterozygous"
    HOMOZYGOUS_ALT = "homozygous alternate"
    UNKNOWN = "unknown"

@dataclass
class SNP:
    """Represents a single nucleotide polymorphism"""
    rsid: str
    chromosome: str
    position: int
    genotype: str
    
    def __str__(self):
        return f"{self.rsid} (chr{self.chromosome}:{self.position}) = {self.genotype}"

@dataclass
class VariantInfo:
    """Information about a genetic variant"""
    rsid: str
    gene: Optional[str]
    trait: str
    risk_allele: Optional[str]
    magnitude: Optional[float]
    source: str
    reference_url: str
    summary: str

@dataclass
class FormatDetectionResult:
    """Result of format detection"""
    format: FileFormat
    confidence: float
    details: Dict[str, any]
    sample_lines: List[str]
    recommendations: List[str]

class DNAFileIdentifier:
    """Identify DNA file formats"""
    
    def __init__(self):
        self.format_patterns = {
            FileFormat.TWENTYTHREE_ANDME: [
                (r'#.*23andMe', 0.9),
                (r'#.*genotyped.*23andMe', 1.0),
                (r'rsid\s+chromosome\s+position\s+genotype', 0.8),
            ],
            FileFormat.ANCESTRY_DNA: [
                (r'#.*AncestryDNA', 0.9),
                (r'rsid\s+chromosome\s+position\s+allele1\s+allele2', 0.85),
            ],
            FileFormat.MY_HERITAGE: [
                (r'#.*MyHeritage', 0.9),
                (r'RSID.*Chromosome.*Position.*Result', 0.85),
            ],
            FileFormat.FAMILY_TREE_DNA: [
                (r'RSID\s+CHROMOSOME\s+POSITION\s+RESULT', 0.85),
                (r'#.*Family Tree DNA', 0.9),
            ],
            FileFormat.VCF: [
                (r'##fileformat=VCF', 1.0),
                (r'#CHROM\s+POS\s+ID\s+REF\s+ALT', 0.95),
            ],
            FileFormat.FASTQ: [
                (r'^@[A-Za-z0-9_:-]+', 0.7),
                (r'^[ACGTN]+$', 0.3),
                (r'^\+', 0.3),
            ],
            FileFormat.FASTA: [
                (r'^>[^\n]+', 0.8),
                (r'^[ACGTN\n]+$', 0.4),
            ],
            FileFormat.SAM: [
                (r'^@HD\s+VN:', 0.95),
                (r'^@SQ\s+SN:', 0.9),
                (r'^@PG\s+ID:', 0.85),
            ],
            FileFormat.GFF: [
                (r'##gff-version', 0.95),
                (r'\t(gene|CDS|exon|transcript)\t', 0.7),
            ],
            FileFormat.BED: [
                (r'^chr\d+\s+\d+\s+\d+', 0.8),
                (r'^track\s+name=', 0.9),
            ],
        }
    
    def _read_file_sample(self, filepath: str, max_lines: int = 100) -> Tuple[List[str], bool]:
        """Read a sample of lines from the file, handling gzip if needed"""
        is_gzipped = filepath.endswith('.gz')
        lines = []
        
        try:
            if is_gzipped:
                with gzip.open(filepath, 'rt') as f:
                    for i, line in enumerate(f):
                        if i >= max_lines:
                            break
                        lines.append(line.rstrip('\n\r'))
            else:
                with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
                    for i, line in enumerate(f):
                        if i >= max_lines:
                            break
                        lines.append(line.rstrip('\n\r'))
        except Exception as e:
            print(f"Error reading file: {e}")
            return [], is_gzipped
        
        return lines, is_gzipped
    
    def _check_binary(self, filepath: str) -> bool:
        """Check if file is binary"""
        try:
            with open(filepath, 'rb') as f:
                chunk = f.read(1024)
                if b'\x00' in chunk:
                    return True
        except Exception:
            return False
        return False
    
    def _analyze_structure(self, lines: List[str]) -> Dict[str, any]:
        """Analyze file structure"""
        if not lines:
            return {}
        
        structure = {
            'total_lines': len(lines),
            'comment_lines': 0,
            'data_lines': 0,
            'column_count': None,
            'delimiter': None,
            'has_rsid': False,
            'has_chromosome': False,
            'has_position': False,
        }
        
        for line in lines[:10]:
            if not line.startswith('#') and line.strip():
                if '\t' in line:
                    structure['delimiter'] = 'tab'
                    structure['column_count'] = len(line.split('\t'))
                elif ',' in line:
                    structure['delimiter'] = 'comma'
                    structure['column_count'] = len(line.split(','))
                break
        
        for line in lines:
            if line.startswith('#'):
                structure['comment_lines'] += 1
            elif line.strip():
                structure['data_lines'] += 1
                if re.search(r'rs\d+', line):
                    structure['has_rsid'] = True
                if re.search(r'\bchr\d+\b|\b\d+\b', line):
                    structure['has_chromosome'] = True
                if re.search(r'\b\d{4,}\b', line):
                    structure['has_position'] = True
        
        return structure
    
    def _match_patterns(self, lines: List[str]) -> Dict[FileFormat, float]:
        """Match file content against known patterns"""
        scores = {fmt: 0.0 for fmt in FileFormat}
        content = '\n'.join(lines[:50])
        
        for format_type, patterns in self.format_patterns.items():
            for pattern, weight in patterns:
                if re.search(pattern, content, re.MULTILINE | re.IGNORECASE):
                    scores[format_type] += weight
        
        max_score = max(scores.values()) if scores.values() else 0
        if max_score > 0:
            scores = {k: v / max_score for k, v in scores.items()}
        
        return scores
    
    def identify(self, filepath: str) -> FormatDetectionResult:
        """Identify the format of a DNA file"""
        if self._check_binary(filepath):
            return FormatDetectionResult(
                format=FileFormat.BAM,
                confidence=0.9,
                details={'file_type': 'binary'},
                sample_lines=[],
                recommendations=["Binary file detected (likely BAM)"]
            )
        
        lines, is_gzipped = self._read_file_sample(filepath)
        
        if not lines:
            return FormatDetectionResult(
                format=FileFormat.UNKNOWN,
                confidence=0.0,
                details={'error': 'Could not read file'},
                sample_lines=[],
                recommendations=["File could not be read or is empty"]
            )
        
        structure = self._analyze_structure(lines)
        pattern_scores = self._match_patterns(lines)
        
        best_format = max(pattern_scores.items(), key=lambda x: x[1])
        
        if best_format[1] < 0.3:
            best_format = (FileFormat.UNKNOWN, 0.0)
        
        recommendations = []
        if best_format[0] in [FileFormat.TWENTYTHREE_ANDME, FileFormat.ANCESTRY_DNA, 
                               FileFormat.MY_HERITAGE, FileFormat.FAMILY_TREE_DNA]:
            recommendations.append(f"Compatible with DNA analyzer - {best_format[0].value} format")
        elif best_format[0] == FileFormat.VCF:
            recommendations.append("VCF format detected - limited support, will extract SNP data")
        else:
            recommendations.append(f"Format {best_format[0].value} not fully supported for SNP analysis")
        
        return FormatDetectionResult(
            format=best_format[0],
            confidence=best_format[1],
            details={'structure': structure, 'is_gzipped': is_gzipped},
            sample_lines=lines[:5],
            recommendations=recommendations
        )
class DNAParser:
    """Parse various DNA file formats"""

    @staticmethod
    def _is_marker_id(marker_id: str) -> bool:
        """Accept both rsIDs and vendor/internal marker IDs."""
        if not marker_id:
            return False

        marker_id = marker_id.strip()
        if marker_id in {'.', '--'}:
            return False

        # Most consumer raw files use rsIDs; 23andMe also uses internal IDs (i*)
        return marker_id.lower().startswith(('rs', 'i', 'chr'))
    
    @staticmethod
    def parse_23andme(filepath: str) -> List[SNP]:
        """Parse 23andMe format files"""
        snps = []
        is_gzipped = filepath.endswith('.gz')
        
        open_func = gzip.open if is_gzipped else open
        mode = 'rt' if is_gzipped else 'r'
        
        with open_func(filepath, mode) as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or not line:
                    continue
                    
                parts = line.split('\t')
                if len(parts) >= 4:
                    marker_id, chromosome, position, genotype = parts[:4]
                    if DNAParser._is_marker_id(marker_id):
                        try:
                            pos = int(position)
                        except ValueError:
                            continue
                        snps.append(SNP(
                            rsid=marker_id,
                            chromosome=chromosome,
                            position=pos,
                            genotype=genotype
                        ))
        return snps
    
    @staticmethod
    def parse_ancestry(filepath: str) -> List[SNP]:
        """Parse AncestryDNA format files"""
        snps = []
        is_gzipped = filepath.endswith('.gz')
        
        open_func = gzip.open if is_gzipped else open
        mode = 'rt' if is_gzipped else 'r'
        
        with open_func(filepath, mode) as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or not line:
                    continue
                    
                parts = line.split('\t')
                if len(parts) >= 5:
                    marker_id, chromosome, position, allele1, allele2 = parts[:5]
                    if DNAParser._is_marker_id(marker_id):
                        genotype = allele1 + allele2
                        try:
                            pos = int(position)
                        except ValueError:
                            continue
                        snps.append(SNP(
                            rsid=marker_id,
                            chromosome=chromosome,
                            position=pos,
                            genotype=genotype
                        ))
        return snps
    
    @staticmethod
    def parse_myheritage(filepath: str) -> List[SNP]:
        """Parse MyHeritage format files"""
        snps = []
        is_gzipped = filepath.endswith('.gz')
        
        open_func = gzip.open if is_gzipped else open
        mode = 'rt' if is_gzipped else 'r'
        
        with open_func(filepath, mode) as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or not line or line.startswith('RSID'):
                    continue
                    
                parts = re.split(r'[,\t]', line)
                if len(parts) >= 4 and DNAParser._is_marker_id(parts[0]):
                    marker_id = parts[0]
                    chromosome = parts[1]
                    position = parts[2]
                    genotype = parts[3]
                    try:
                        pos = int(position)
                    except ValueError:
                        continue
                    
                    snps.append(SNP(
                        rsid=marker_id,
                        chromosome=chromosome,
                        position=pos,
                        genotype=genotype
                    ))
        return snps
    
    @staticmethod
    def parse_vcf(filepath: str) -> List[SNP]:
        """Parse VCF format files (proper extraction)"""
        snps = []
        is_gzipped = filepath.endswith('.gz')
        
        open_func = gzip.open if is_gzipped else open
        mode = 'rt' if is_gzipped else 'r'
        
        print("Parsing VCF file (this may take a moment)...")
        
        # First pass - check if file has rsIDs
        has_rsids = False
        with open_func(filepath, mode) as f:
            for i, line in enumerate(f):
                if i > 1000:  # Check first 1000 data lines
                    break
                if line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) >= 3 and parts[2].startswith('rs'):
                    has_rsids = True
                    break
        
        if not has_rsids:
            print("  ⚠️  This VCF file does not contain rsIDs in the ID column.")
            print("  📝 VCF files from sequencing often use '.' instead of rsIDs.")
            print("  💡 Attempting to look up rsIDs using chromosome positions...")
            print("      (This will be slower but more thorough)\n")
        
        with open_func(filepath, mode) as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                
                # Skip header and comment lines
                if line.startswith('#') or not line:
                    continue
                
                # VCF format: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE(S)
                parts = line.split('\t')
                
                if len(parts) < 5:
                    continue
                
                chrom = parts[0]
                pos = parts[1]
                rsid = parts[2]
                ref = parts[3]
                alt = parts[4]
                
                # Clean chromosome name (remove 'chr' prefix if present)
                if chrom.startswith('chr'):
                    chrom = chrom[3:]
                
                # Handle VCF files without rsIDs
                if rsid == '.' or not rsid.startswith('rs'):
                    # Create a position-based identifier
                    rsid = f"chr{chrom}:{pos}"
                
                # Determine genotype from sample columns if available
                genotype = None
                
                if len(parts) >= 10:
                    # There's a FORMAT and at least one SAMPLE column
                    format_field = parts[8]
                    sample_field = parts[9]
                    
                    # Split format and sample
                    format_keys = format_field.split(':')
                    sample_values = sample_field.split(':')
                    
                    # Look for GT (genotype) field
                    if 'GT' in format_keys:
                        gt_index = format_keys.index('GT')
                        if gt_index < len(sample_values):
                            gt = sample_values[gt_index]
                            
                            # Convert VCF genotype to nucleotide genotype
                            # GT can be like: 0/0, 0/1, 1/1, 0|1, etc.
                            # 0 = reference allele, 1 = first alternate, 2 = second alternate, etc.
                            gt_clean = gt.replace('|', '/').replace('.', '0')
                            
                            if '/' in gt_clean:
                                alleles = gt_clean.split('/')
                                
                                # Build nucleotide genotype
                                nucleotides = []
                                for allele in alleles[:2]:  # Only take first two alleles
                                    try:
                                        allele_idx = int(allele)
                                        if allele_idx == 0:
                                            nucleotides.append(ref[0] if ref else 'N')
                                        else:
                                            # Get alternate allele
                                            alt_alleles = alt.split(',')
                                            if allele_idx - 1 < len(alt_alleles):
                                                alt_val = alt_alleles[allele_idx - 1]
                                                # Handle special VCF values
                                                if alt_val == '<NON_REF>' or alt_val.startswith('<'):
                                                    nucleotides.append(ref[0] if ref else 'N')
                                                else:
                                                    nucleotides.append(alt_val[0] if alt_val else 'N')
                                            else:
                                                nucleotides.append('N')
                                    except (ValueError, IndexError):
                                        nucleotides.append('N')
                                
                                genotype = ''.join(nucleotides)
                
                # If we couldn't determine genotype, use REF+ALT as a fallback
                if not genotype or genotype == 'NN':
                    # For variants without sample data, just show what variants exist
                    if alt and alt != '.' and not alt.startswith('<'):
                        alt_first = alt.split(',')[0] if ',' in alt else alt
                        genotype = ref[0] + alt_first[0] if ref and alt_first else 'NN'
                    else:
                        genotype = ref[0] * 2 if ref else 'NN'
                
                try:
                    snps.append(SNP(
                        rsid=rsid,
                        chromosome=chrom,
                        position=int(pos),
                        genotype=genotype
                    ))
                except ValueError:
                    # Skip if position is not a valid integer
                    continue
                
                # Progress indicator for large files
                if line_num % 10000 == 0:
                    print(f"  Processed {line_num:,} lines, found {len(snps):,} variants...")
        
        print(f"  Completed! Found {len(snps):,} variants")
        
        if not has_rsids:
            print(f"\n  ℹ️  Note: This VCF uses position-based identifiers (chr:pos)")
            print(f"  ℹ️  Database lookups may be limited without standard rsIDs")
            print(f"  💡 Consider converting positions to rsIDs using dbSNP or similar tools\n")
        
        return snps
class VariantDatabase:
    """Interface for querying variant databases"""
    
    def __init__(self, db_path: Optional[str] = None, use_online: bool = True, verify_ssl: bool = True):
        self.db_path = db_path
        self.use_online = use_online
        self.verify_ssl = verify_ssl
        self.conn = None
        self.failed_queries = set()  # Track failed queries to avoid retrying
        
        if db_path:
            # Create directory if it doesn't exist
            db_dir = Path(db_path).parent
            if db_dir and not db_dir.exists():
                db_dir.mkdir(parents=True, exist_ok=True)
            
            self.conn = sqlite3.connect(db_path)
            self._init_db()
    
    def _init_db(self):
        """Initialize local database schema"""
        if self.conn:
            cursor = self.conn.cursor()
            cursor.execute('''
                CREATE TABLE IF NOT EXISTS variants (
                    rsid TEXT PRIMARY KEY,
                    gene TEXT,
                    trait TEXT,
                    risk_allele TEXT,
                    magnitude REAL,
                    source TEXT,
                    reference_url TEXT,
                    summary TEXT
                )
            ''')
            self.conn.commit()
    
    def query_opensnp(self, rsid: str) -> Optional[VariantInfo]:
        """Query OpenSNP API for variant information"""
        if not self.use_online or rsid in self.failed_queries:
            return None
            
        try:
            url = f"https://opensnp.org/snps/{rsid}.json"
            for attempt in range(3):
                try:
                    response = requests.get(url, timeout=10, verify=self.verify_ssl)
                    break
                except requests.exceptions.RequestException:
                    if attempt == 2:
                        self.failed_queries.add(rsid)
                        return None
                    time.sleep(1.5 ** attempt)
            else:
                return None
#            response = requests.get(url, timeout=10, verify=self.verify_ssl)
            
            if response.status_code == 200:
                data = response.json()
                summary = data.get('summary', 'No summary available')
                
                return VariantInfo(
                    rsid=rsid,
                    gene=None,
                    trait=summary[:100] if summary else "Unknown",
                    risk_allele=None,
                    magnitude=None,
                    source="OpenSNP",
                    reference_url=f"https://opensnp.org/snps/{rsid}",
                    summary=summary
                )
            elif response.status_code == 404:
                # SNP not found in database
                self.failed_queries.add(rsid)
                return None
            else:
                self.failed_queries.add(rsid)
                return None
                
        except requests.exceptions.SSLError as e:
            if len(self.failed_queries) == 0:
                print(f"\n⚠ SSL Certificate Error with OpenSNP!")
                print(f"  The --no-ssl-verify flag is active but OpenSNP may be unreachable.")
                print(f"  Consider using a local database instead: --db variants.db\n")
            self.failed_queries.add(rsid)
            return None
        except requests.exceptions.Timeout:
            self.failed_queries.add(rsid)
            return None
        except requests.exceptions.ConnectionError:
            if len(self.failed_queries) == 0:
                print(f"\n⚠ Connection Error: Cannot reach OpenSNP")
                print(f"  Check your internet connection or use --offline with a local database\n")
            self.failed_queries.add(rsid)
            return None
        except requests.exceptions.RequestException:
            self.failed_queries.add(rsid)
            return None
        except Exception:
            self.failed_queries.add(rsid)
            return None
    
    def query_myvariant_by_position(self, chromosome: str, position: int) -> Optional[VariantInfo]:
        """Query MyVariant.info using chromosome position to find rsID and variant info"""
        if not self.use_online:
            return None
        
        try:
            # Query using genomic coordinates (hg38/GRCh38 is default)
            url = f"https://myvariant.info/v1/query?q=dbsnp.chrom:{chromosome}%20AND%20dbsnp.hg38.start:{position}"
            for attempt in range(3):
                try:
                    response = requests.get(url, timeout=10, verify=self.verify_ssl)
                    break
                except requests.exceptions.RequestException:
                    if attempt == 2:
                        self.failed_queries.add(rsid)
                        return None
                    time.sleep(1.5 ** attempt)
            else:
                return None
#            response = requests.get(url, timeout=10, verify=self.verify_ssl)
            
            if response.status_code == 200:
                data = response.json()
                
                if 'hits' in data and len(data['hits']) > 0:
                    hit = data['hits'][0]
                    
                    # Try to get rsID
                    rsid = None
                    if 'dbsnp' in hit:
                        if 'rsid' in hit['dbsnp']:
                            rsid_val = hit['dbsnp']['rsid']
                            if isinstance(rsid_val, str):
                                rsid = rsid_val
                            elif isinstance(rsid_val, list) and len(rsid_val) > 0:
                                rsid = rsid_val[0]
                    
                    if not rsid:
                        rsid = f"chr{chromosome}:{position}"
                    
                    # Extract other information
                    gene = None
                    trait = "Variant found"
                    summary = ""
                    
                    if 'dbsnp' in hit and 'gene' in hit['dbsnp']:
                        gene_info = hit['dbsnp']['gene']
                        if isinstance(gene_info, dict) and 'symbol' in gene_info:
                            gene = gene_info['symbol']
                        elif isinstance(gene_info, list) and len(gene_info) > 0:
                            if isinstance(gene_info[0], dict) and 'symbol' in gene_info[0]:
                                gene = gene_info[0]['symbol']
                    
                    if 'clinvar' in hit:
                        clinvar = hit['clinvar']
                        if 'rcv' in clinvar:
                            rcv_list = clinvar['rcv'] if isinstance(clinvar['rcv'], list) else [clinvar['rcv']]
                            for rcv in rcv_list[:1]:
                                if 'clinical_significance' in rcv:
                                    trait = rcv['clinical_significance']
                                if 'conditions' in rcv:
                                    conditions = rcv['conditions']
                                    if isinstance(conditions, dict) and 'name' in conditions:
                                        summary = conditions['name']
                                    elif isinstance(conditions, list) and len(conditions) > 0:
                                        if isinstance(conditions[0], dict) and 'name' in conditions[0]:
                                            summary = conditions[0]['name']
                    
                    if not summary:
                        summary = f"Variant at chr{chromosome}:{position}" + (f" in gene {gene}" if gene else "")
                    
                    return VariantInfo(
                        rsid=rsid,
                        gene=gene,
                        trait=trait,
                        risk_allele=None,
                        magnitude=None,
                        source="MyVariant.info (position lookup)",
                        reference_url=f"https://myvariant.info/v1/variant/chr{chromosome}:g.{position}",
                        summary=summary
                    )
                    
        except Exception:
            pass
        
        return None
    
    def query_snpedia_proxy(self, rsid: str) -> Optional[VariantInfo]:
        """Query SNPedia information via MyVariant.info API (alternative source)"""
        if not self.use_online or rsid in self.failed_queries:
            return None
        
        try:
            # MyVariant.info aggregates data from multiple sources including ClinVar
            url = f"https://myvariant.info/v1/query?q=dbsnp.rsid:{rsid}"
            for attempt in range(3):
                try:
                    response = requests.get(url, timeout=10, verify=self.verify_ssl)
                    break
                except requests.exceptions.RequestException:
                    if attempt == 2:
                        self.failed_queries.add(rsid)
                        return None
                    time.sleep(1.5 ** attempt)
            else:
                return None
#            response = requests.get(url, timeout=10, verify=self.verify_ssl)
            
            if response.status_code == 200:
                data = response.json()
                
                if 'hits' in data and len(data['hits']) > 0:
                    hit = data['hits'][0]
                    
                    # Extract information
                    gene = None
                    trait = "Variant found"
                    summary = ""
                    
                    # Try to get gene information
                    if 'dbsnp' in hit and 'gene' in hit['dbsnp']:
                        gene_info = hit['dbsnp']['gene']
                        if isinstance(gene_info, dict) and 'symbol' in gene_info:
                            gene = gene_info['symbol']
                        elif isinstance(gene_info, list) and len(gene_info) > 0:
                            if isinstance(gene_info[0], dict) and 'symbol' in gene_info[0]:
                                gene = gene_info[0]['symbol']
                    
                    # Try to get clinical significance
                    if 'clinvar' in hit:
                        clinvar = hit['clinvar']
                        if 'rcv' in clinvar:
                            rcv_list = clinvar['rcv'] if isinstance(clinvar['rcv'], list) else [clinvar['rcv']]
                            for rcv in rcv_list[:1]:  # Take first entry
                                if 'clinical_significance' in rcv:
                                    trait = rcv['clinical_significance']
                                if 'conditions' in rcv:
                                    conditions = rcv['conditions']
                                    if isinstance(conditions, dict) and 'name' in conditions:
                                        summary = conditions['name']
                                    elif isinstance(conditions, list) and len(conditions) > 0:
                                        if isinstance(conditions[0], dict) and 'name' in conditions[0]:
                                            summary = conditions[0]['name']
                    
                    if not summary:
                        summary = f"Variant in gene {gene}" if gene else "Genetic variant"
                    
                    return VariantInfo(
                        rsid=rsid,
                        gene=gene,
                        trait=trait,
                        risk_allele=None,
                        magnitude=None,
                        source="MyVariant.info/ClinVar",
                        reference_url=f"https://myvariant.info/v1/variant/{rsid}",
                        summary=summary
                    )
                else:
                    return None
                    
        except Exception:
            return None
   
    def query_local(self, rsid: str) -> Optional[VariantInfo]:
        """Query local database for variant information"""
        if not self.conn:
            return None
            
        cursor = self.conn.cursor()
        cursor.execute('SELECT * FROM variants WHERE rsid = ?', (rsid,))
        row = cursor.fetchone()
        
        if row:
            return VariantInfo(
                rsid=row[0],
                gene=row[1],
                trait=row[2],
                risk_allele=row[3],
                magnitude=row[4],
                source=row[5],
                reference_url=row[6],
                summary=row[7]
            )
        return None
    
    def add_to_local(self, variant_info: VariantInfo):
        """Add variant information to local database"""
        if not self.conn:
            return
            
        cursor = self.conn.cursor()
        cursor.execute('''
            INSERT OR REPLACE INTO variants 
            (rsid, gene, trait, risk_allele, magnitude, source, reference_url, summary)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        ''', (
            variant_info.rsid,
            variant_info.gene,
            variant_info.trait,
            variant_info.risk_allele,
            variant_info.magnitude,
            variant_info.source,
            variant_info.reference_url,
            variant_info.summary
        ))
        self.conn.commit()
    
    def query(self, rsid: str, chromosome: str = None, position: int = None) -> Optional[VariantInfo]:
        """Query for variant information (checks local first, then online sources)"""
        # Try local database first
        info = self.query_local(rsid)
        if info:
            return info
        
        # Try online sources
        if self.use_online:
            # If this is a position-based identifier (chr:pos format), try position lookup
            if rsid.startswith('chr') and ':' in rsid and chromosome and position:
                info = self.query_myvariant_by_position(chromosome, position)
                if info and self.conn:
                    self.add_to_local(info)
                    return info
            
            # If we have a real rsID, try standard lookups
            if rsid.startswith('rs'):
                # Try MyVariant.info first (more reliable)
                info = self.query_snpedia_proxy(rsid)
                if info and self.conn:
                    self.add_to_local(info)
                    return info
                
                # Fall back to OpenSNP
                info = self.query_opensnp(rsid)
                if info and self.conn:
                    self.add_to_local(info)
                return info
        
        return None
    
    def close(self):
        """Close database connection"""
        if self.conn:
            self.conn.close()
class TraitPredictor:
    """Predicts physical traits based on established genetic markers"""
    
    @staticmethod
    def predict_blood_type(snps: List['SNP']) -> str:
        user_data = {s.rsid: s.genotype.upper() for s in snps}
        
        o_gt  = user_data.get("rs8176719", "--").replace("-", "D")
        ab_gt = user_data.get("rs8176746", "--")
        
        if o_gt == "--":
            return "Inconclusive (missing rs8176719)"
        
        is_type_O = (len(o_gt) == 2 and o_gt == "DD")
        
        if is_type_O:
            return "Type O"
        
        a = ab_gt.count("A")
        g = ab_gt.count("G")
        
        if a == 2:   return "Type A"
        if g == 2:   return "Type B"
        if a >= 1 and g >= 1: return "Type AB"
        
        return "Inconclusive (missing/incomplete rs8176746)"
    
    TRAIT_SNPS = {
        # --- Appearance ---
        "rs12913832": {
            "type": "Eye Color", "gene": "HERC2",
            "GG": "Likely Blue", "AG": "Likely Brown/Hazel", "AA": "Likely Brown"
        },
        # --- Performance & Metabolism ---
        "rs1815739": {
            "type": "Muscle Fiber Type", "gene": "ACTN3",
            "CC": "Likely Sprinter (Power/Sprinting advantage)",
            "CT": "Mixed (Average power/endurance)",
            "TT": "Likely Endurance (Potential advantage in long-distance)"
        },
        "rs762551": {
            "type": "Caffeine Metabolism", "gene": "CYP1A2",
            "AA": "Fast Metabolizer (Higher caffeine tolerance)",
            "AC": "Slow Metabolizer (Sensitive to caffeine)",
            "CC": "Slow Metabolizer (High sensitivity)"
        },
        # --- Dietary Sensitivities ---
        "rs4988235": {
            "type": "Lactose Intolerance", "gene": "MCM6",
            "CC": "Likely Intolerant", "CT": "Likely Tolerant", "TT": "Likely Tolerant"
        },
        "rs72921001": {
            "type": "Cilantro Taste", "gene": "OR6A2",
            "CC": "Likely thinks cilantro tastes like soap",
            "CT": "Likely normal taste", "TT": "Likely normal taste"
        },
        # --- Lifestyle & Metabolism ---
        "rs671": {
            "type": "Alcohol Flush Reaction", "gene": "ALDH2",
            "GG": "Normal metabolism", 
            "AG": "Likely Flush (Slow acetaldehyde breakdown)", 
            "AA": "Severe Flush (High sensitivity to alcohol)"
        },
        "rs2282679": {
            "type": "Vitamin D Levels", "gene": "GC",
            "TT": "Likely Normal levels", 
            "TG": "Intermediate levels", 
            "GG": "Likely lower Vitamin D levels"
        },
        "rs12248560": {
        "type": "Hepatic Metabolism (CYP2C19)",
        "gene": "CYP2C19",
        "CC": "Rapid Metabolizer (Increased enzyme activity)",
        "CT": "Rapid/Normal Metabolizer",
        "TT": "Normal Metabolizer"
        },
        "rs1057910": {
            "type": "Hepatic Metabolism (CYP2C9)",
            "gene": "CYP2C9",
            "AA": "Normal Metabolizer",
            "AC": "Intermediate Metabolizer (Reduced enzyme activity)",
            "CC": "Poor Metabolizer (Significant reduction in activity)"
        },
        "rs4149056": {
            "type": "Statin-Induced Myopathy Risk",
            "gene": "SLCO1B1",
            "TT": "Normal Risk",
            "TC": "Intermediate Risk (Lower hepatic uptake)",
            "CC": "High Risk (Reduced liver clearance)"
        },
        # --- Sensory ---
        "rs713598": {
            "type": "Bitter Taste Sensitivity", "gene": "TAS2R38",
            "CC": "Super-taster (Very sensitive to bitter)",
            "CG": "Average taster",
            "GG": "Non-taster (Low sensitivity to bitter greens)"
        },
        # --- Sleep (Chronotype) ---
        "rs12140124": {
            "type": "Sleep Duration", "gene": "DEC2",
            "CC": "Normal sleeper",
            "CG": "Likely Natural Short Sleeper (High energy with less sleep)"
        },
        "rs1801260": {
            "type": "Morning/Night Person", "gene": "CLOCK",
            "AA": "Likely a Morning Lark",
            "AG": "Neutral / Intermediate",
            "GG": "Likely a Night Owl"
        },
        # --- Appearance ---
        "rs1426654": {
            "type": "Skin Pigmentation", "gene": "SLC24A5",
            "GG": "Associated with darker skin tones",
            "AG": "Intermediate",
            "AA": "Associated with lighter skin tones"
        },
        # --- Hair & Scalp ---
        "rs1160312": {
            "type": "Male Pattern Baldness", "gene": "AR/EDA2R",
            "GG": "Normal risk", 
            "AG": "Increased risk of early hair loss", 
            "AA": "Higher risk of male pattern baldness"
        },
        # --- Disease Predispositions (Risk Markers) ---
        "rs7412": {
            "type": "Alzheimer's Risk (ApoE)", "gene": "APOE",
            "CC": "Associated with ApoE4 (Increased risk)",
            "CT": "Carrier of risk allele",
            "TT": "Associated with ApoE2 (Protective)"
        },
        "rs13266634": {
            "type": "Type 2 Diabetes Risk", "gene": "SLC30A8",
            "CC": "Typical risk",
            "CT": "Increased risk",
            "TT": "Slightly reduced risk"
        },
        "rs10757278": {
            "type": "Heart Disease Risk", "gene": "9p21",
            "GG": "Typical risk",
            "AG": "Increased risk",
            "AA": "Significantly higher risk of coronary artery disease"
        },
        "rs12255372": {
            "type": "Type 2 Diabetes (TCF7L2)", "gene": "TCF7L2",
            "GG": "Normal risk",
            "GT": "Increased risk",
            "TT": "Highest genetic risk for T2D"
        },
        # --- Sensory: Hearing & Tinnitus ---
        "rs10817092": {
            "cat": "Sensory", "type": "Chronic Tinnitus Risk", "gene": "MET (near)",
            "TT": "Increased Risk", "CT": "Slightly Increased Risk", "CC": "Typical"
        },
        "rs4919555": {
            "cat": "Sensory", "type": "Noise-Induced Tinnitus", "gene": "TRIOBP",
            "CC": "Higher Susceptibility", "CT": "Typical", "TT": "Typical"
        },
        "rs80338939": {
            "cat": "Sensory", "type": "Connexin 26 (GJB2)", "gene": "GJB2",
            "DI": "Pathogenic Mutation Found", "II": "Normal", "--": "Not Found"
        },
        "rs11928865": {
            "cat": "Sensory", "type": "Age-Related Hearing", "gene": "GRM7",
            "AA": "Increased Risk", "AG": "Typical", "GG": "Typical"
        },
        "rs267606617": {
            "cat": "Sensory", "type": "Antibiotic Sensitivity", "gene": "MT-RNR1",
            "G": "High Risk (Avoid Aminoglycosides)", "A": "Normal"
        },
        # --- Immune & Allergies ---
        "rs1156361": {
            "cat": "Immune", "type": "Environmental Allergies", "gene": "TLR1",
            "AA": "High Sensitivity (Hay fever/Dust)", "AG": "Moderate", "GG": "Typical"
        },
        "rs7192": {
            "cat": "Immune", "type": "Peanut Allergy Risk", "gene": "HLA-DRA",
            "TT": "Increased Risk", "CT": "Typical", "CC": "Typical"
        },
        "rs8069176": {
            "cat": "Immune", "type": "Asthma Predisposition", "gene": "ORMDL3",
            "GG": "Increased Risk", "AG": "Typical", "AA": "Typical"
        },
        # --- Clinical / Breast Cancer Risk ---
        # Note: These are specific 'pathogenic' variants, not just general traits.
        "rs397507246": {
            "cat": "Clinical", "type": "BRCA1 Mutation", "gene": "BRCA1",
            "--": "Not found", 
            "DI": "Pathogenic (185delAG mutation found)", 
            "II": "Normal (No mutation found)"
        },
        "rs80357372": {
            "cat": "Clinical", "type": "BRCA2 Mutation", "gene": "BRCA2",
            "--": "Not found", 
            "DI": "Pathogenic (6174delT mutation found)", 
            "II": "Normal (No mutation found)"
        },
        "rs11571833": {
            "cat": "Clinical", "type": "BRCA2 Risk Variant", "gene": "BRCA2",
            "AA": "Increased risk (Minor allele)", 
            "AT": "Slightly increased risk", 
            "TT": "Normal risk"
        },
        # --- Genealogy / Continental Origins ---
        "rs3827760": {
            "cat": "Genealogy", "type": "East Asian Origin", "gene": "EDAR",
            "AA": "Strongly associated with East Asian/Native American ancestry",
            "AG": "Likely mixed ancestry",
            "GG": "Likely European/African/South Asian ancestry"
        },
        "rs12913832": {
            "cat": "Genealogy", "type": "European Origin", "gene": "HERC2",
            "GG": "Strongly associated with Northern/Central European ancestry",
            "AG": "Common in European/Mediterranean populations",
            "AA": "Common in Global populations (African/Asian/Native American)"
        },
        "rs2814778": {
            "cat": "Genealogy", "type": "African Origin", "gene": "DARC",
            "CC": "Strongly associated with Sub-Saharan African ancestry",
            "TC": "Likely mixed ancestry",
            "TT": "Common in non-African populations"
        },
        "rs4988235": {
            "cat": "Genealogy", "type": "Northern European Origin", "gene": "MCM6",
            "TT": "Strongly associated with Northern European ancestry (Lactase persistence)",
            "TC": "Common in European/Middle Eastern populations",
            "CC": "Common in Global populations"
        },
        # --- Deep Ancestry & Ancient Migrations ---
        "rs1834640": {
            "cat": "Genealogy", "type": "South Asian / Indian Origin", "gene": "SLC24A5",
            "GG": "Strongly associated with South Asian populations",
            "AG": "Mixed ancestry indicator",
            "AA": "Common in European/African populations"
        },
        "rs17822931": {
            "cat": "Genealogy", "type": "Native American / East Asian Marker", "gene": "ABCC11",
            "AA": "Strongly associated with East Asian/Indigenous American (Dry earwax type)",
            "AG": "Likely mixed ancestry",
            "GG": "Common in African/European populations (Wet earwax type)"
        },
        # --- Archaic Human DNA ---
        "rs1156361": {
            "cat": "Genealogy", "type": "Neanderthal Variant (Immune)", "gene": "TLR1",
            "GG": "No Neanderthal-derived variant",
            "AG": "Carries one Neanderthal-derived variant (Associated with allergy sensitivity)",
            "AA": "Homozygous for Neanderthal-derived variant"
        },
        # --- Geographic Specifics ---
        "rs12628043": {
            "cat": "Genealogy", "type": "Middle Eastern / Mediterranean", "gene": "HFE",
            "CC": "Common in Middle Eastern and Southern European populations",
            "CT": "Intermediate",
            "TT": "More frequent in Northern European populations"
        },
        # --- Behavioral & Reward Sensitivity ---
        "rs1800497": {
            "cat": "Behavioral", "type": "Dopamine Reward (DRD2)", "gene": "ANKK1",
            "CC": "Normal receptor density", 
            "CT": "Reduced density (Reward Deficiency Risk)", 
            "TT": "Significantly reduced (High seeking behavior)"
        },
        "rs16969968": {
            "cat": "Behavioral", "type": "Nicotine Dependence", "gene": "CHRNA5",
            "GG": "Typical risk", 
            "GA": "Increased dependence risk", 
            "AA": "High risk (Heavy smoking phenotype)"
        },
        "rs1799971": {
            "cat": "Behavioral", "type": "Opioid/Alcohol Reward", "gene": "OPRM1",
            "AA": "Typical response", 
            "AG": "High Euphoria from Alcohol / Pain resistance", 
            "GG": "High Alcoholism Risk / Opioid resistance"
        },
        "rs1799990": {
            "cat": "Behavioral", "type": "Food Cravings/Satiety", "gene": "FTO",
            "TT": "Normal satiety", 
            "TA": "Increased food cravings", 
            "AA": "High risk of binge eating/obesity"
        },
        # --- Blood Group Markers ---
        "rs8176719": {
            "cat": "Blood Type", "type": "O Marker", "gene": "ABO", "DD": "Type O", "II": "Non-O", "DI": "Non-O (Carrier)"
        },
        "rs8176746": {
            "cat": "Blood Type", "type": "A/B Marker", "gene": "ABO", "AA": "Type A", "GG": "Type B", "AG": "Type AB"
        },
        "rs590787": {
            "cat": "Blood Type", "type": "Rh Factor", "gene": "RHD", "CC": "Rh Positive", "CT": "Rh Positive", "TT": "Rh Negative"
        },
        # --- ADHD & Neurodevelopmental ---
        "rs1800497": {
            "cat": "Neurodevelopmental", "type": "ADHD Risk (DRD2)", "gene": "ANKK1/DRD2",
            "TT": "Increased ADHD risk (Reduced dopamine receptors)",
            "CT": "Moderate ADHD risk",
            "CC": "Typical ADHD risk"
        },
        "rs4680": {
            "cat": "Neurodevelopmental", "type": "ADHD/Impulsivity (COMT)", "gene": "COMT",
            "AA": "Worrier type (Lower dopamine breakdown, better memory, higher anxiety)",
            "AG": "Intermediate (Balanced)",
            "GG": "Warrior type (Faster dopamine breakdown, better stress handling, ADHD risk)"
        },
        "rs6323": {
            "cat": "Neurodevelopmental", "type": "ADHD/Aggression", "gene": "MAOA",
            "TT": "Higher MAOA activity (Lower ADHD/aggression risk)",
            "GT": "Intermediate",
            "GG": "Lower MAOA activity (Increased ADHD/impulsivity risk)"
        },
        "rs1545843": {
            "cat": "Neurodevelopmental", "type": "ADHD Susceptibility", "gene": "NOS1",
            "AA": "Increased ADHD risk",
            "AC": "Moderate risk",
            "CC": "Typical risk"
        },
        # --- Physical Malformations & Developmental Disorders ---
        "rs2066807": {
            "cat": "Physical Development", "type": "Cleft Lip/Palate Risk", "gene": "IRF6",
            "GG": "Higher risk of cleft lip/palate",
            "AG": "Moderate risk",
            "AA": "Lower risk"
        },
        "rs861539": {
            "cat": "Physical Development", "type": "Cleft Lip/Palate", "gene": "MSX1",
            "TT": "Increased risk",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        "rs1801133": {
            "cat": "Physical Development", "type": "Neural Tube Defects (MTHFR)", "gene": "MTHFR",
            "TT": "Significantly reduced folate metabolism (High NTD risk)",
            "CT": "Reduced folate metabolism (Moderate NTD risk)",
            "CC": "Normal folate metabolism"
        },
        "rs1801131": {
            "cat": "Physical Development", "type": "Neural Tube Defects (MTHFR A1298C)", "gene": "MTHFR",
            "CC": "Reduced enzyme activity (Increased NTD risk)",
            "AC": "Moderate reduction",
            "AA": "Normal enzyme activity"
        },
        "rs2235371": {
            "cat": "Physical Development", "type": "Congenital Heart Defects", "gene": "MTHFD1",
            "GG": "Increased risk of heart malformations",
            "AG": "Moderate risk",
            "AA": "Lower risk"
        },
        "rs10519297": {
            "cat": "Physical Development", "type": "Clubfoot Risk", "gene": "PITX1",
            "AA": "Higher risk of clubfoot",
            "AG": "Moderate risk",
            "GG": "Lower risk"
        },
        # --- Autism Spectrum & Developmental ---
        "rs4307059": {
            "cat": "Neurodevelopmental", "type": "Autism Spectrum Risk", "gene": "CDH10",
            "AA": "Increased ASD risk",
            "AC": "Moderate risk",
            "CC": "Typical risk"
        },
        "rs2710102": {
            "cat": "Neurodevelopmental", "type": "Autism Spectrum", "gene": "SEMA5A",
            "CC": "Increased ASD risk",
            "CG": "Moderate risk",
            "GG": "Lower risk"
        },
        "rs1858830": {
            "cat": "Neurodevelopmental", "type": "Autism Risk", "gene": "CNTNAP2",
            "CC": "Increased autism risk (Language/social development)",
            "CT": "Moderate risk",
            "TT": "Lower risk"
        },
        # --- Skeletal & Connective Tissue ---
        "rs1800012": {
            "cat": "Physical Development", "type": "Ehlers-Danlos Risk (Collagen)", "gene": "COL1A1",
            "TT": "Increased risk of connective tissue disorders",
            "GT": "Carrier (may have mild symptoms)",
            "GG": "Normal collagen production"
        },
        "rs143383": {
            "cat": "Physical Development", "type": "Scoliosis Risk", "gene": "LBX1",
            "GG": "Higher scoliosis risk",
            "AG": "Moderate risk",
            "AA": "Lower risk"
        },
        "rs11190870": {
            "cat": "Physical Development", "type": "Scoliosis Susceptibility", "gene": "GPR126",
            "TT": "Increased scoliosis risk",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        # --- Dyslexia & Learning Disabilities ---
        "rs3743205": {
            "cat": "Neurodevelopmental", "type": "Dyslexia Risk", "gene": "DYX1C1",
            "TT": "Increased dyslexia risk",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        "rs6935076": {
            "cat": "Neurodevelopmental", "type": "Reading Disability", "gene": "KIAA0319",
            "TT": "Higher dyslexia risk",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        # --- Hormonal & Growth ---
        "rs6897932": {
            "cat": "Physical Development", "type": "Short Stature Risk", "gene": "ZBTB38",
            "CC": "Associated with shorter height",
            "CT": "Intermediate",
            "TT": "Associated with taller height"
        },
        "rs6258": {
            "cat": "Physical Development", "type": "Growth Hormone Sensitivity", "gene": "GHR",
            "CC": "Reduced GH sensitivity (shorter stature)",
            "CA": "Intermediate",
            "AA": "Normal GH sensitivity"
        },
        # --- DSD (Differences of Sex Development) ---
        "rs1805386": {
            "cat": "DSD", "type": "Androgen Insensitivity (AR)", "gene": "AR",
            "TT": "Normal androgen receptor function",
            "CT": "Potential partial androgen insensitivity",
            "CC": "Risk of androgen insensitivity syndrome"
        },
        "rs523349": {
            "cat": "DSD", "type": "5-Alpha Reductase Deficiency", "gene": "SRD5A2",
            "GG": "Normal enzyme activity",
            "AG": "Reduced 5α-reductase activity",
            "AA": "Significantly reduced (Risk of 5-ARD)"
        },
        "rs17268729": {
            "cat": "DSD", "type": "Congenital Adrenal Hyperplasia (CAH)", "gene": "CYP21A2",
            "CC": "Normal cortisol synthesis",
            "CT": "Carrier for 21-hydroxylase deficiency",
            "TT": "Risk of CAH (virilization in females)"
        },
        "rs6152": {
            "cat": "DSD", "type": "Androgen Receptor Sensitivity", "gene": "AR",
            "GG": "Normal AR CAG repeats",
            "AG": "Moderate AR sensitivity",
            "AA": "Lower androgen sensitivity"
        },
        "rs1799983": {
            "cat": "DSD", "type": "Testosterone Production", "gene": "NOS3",
            "GG": "Normal nitric oxide/testosterone production",
            "GT": "Moderate production",
            "TT": "Reduced production (may affect development)"
        },
        "rs10046": {
            "cat": "DSD", "type": "Aromatase Activity (Estrogen)", "gene": "CYP19A1",
            "TT": "High aromatase (more testosterone→estrogen)",
            "CT": "Moderate aromatase activity",
            "CC": "Lower aromatase activity"
        },
        "rs727428": {
            "cat": "DSD", "type": "Hypospadias Risk", "gene": "ATF3",
            "AA": "Increased hypospadias risk",
            "AG": "Moderate risk",
            "GG": "Lower risk"
        },
        "rs1800588": {
            "cat": "DSD", "type": "Sex Hormone Binding Globulin", "gene": "SHBG",
            "AA": "Higher SHBG (less free testosterone)",
            "AG": "Moderate SHBG levels",
            "GG": "Lower SHBG (more free testosterone)"
        },
        "rs6259": {
            "cat": "DSD", "type": "Luteinizing Hormone Receptor", "gene": "LHCGR",
            "CC": "Normal LH receptor function",
            "CT": "Moderate sensitivity",
            "TT": "Reduced LH sensitivity (affects gonadal development)"
        },
        "rs2470144": {
            "cat": "DSD", "type": "Müllerian Development", "gene": "AMH",
            "GG": "Normal anti-Müllerian hormone",
            "AG": "Moderate AMH levels",
            "AA": "Altered AMH (may affect reproductive tract development)"
        },
        "rs1799941": {
            "cat": "DSD", "type": "Gonadal Differentiation (SRY-related)", "gene": "SOX9",
            "AA": "Normal testicular development pathway",
            "AG": "Intermediate",
            "GG": "Altered SOX9 expression (risk of gonadal dysgenesis)"
        },
        "rs104893877": {
            "cat": "DSD", "type": "Swyer Syndrome Risk (SRY)", "gene": "SRY",
            "XY": "Normal male development pathway",
            "--": "Potential SRY deletion/mutation (XY female)"
        },
        "rs17822931": {
            "cat": "DSD", "type": "Persistent Müllerian Duct Syndrome", "gene": "AMH/AMHR2",
            "CC": "Normal Müllerian regression in males",
            "CT": "Partial regression",
            "TT": "Risk of PMDS (retained female structures in males)"
        },
        "rs121912658": {
            "cat": "DSD", "type": "17β-HSD3 Deficiency", "gene": "HSD17B3",
            "GG": "Normal testosterone synthesis",
            "AG": "Reduced synthesis",
            "AA": "Severely reduced (undervirilization in XY individuals)"
        },
        "rs121908120": {
            "cat": "DSD", "type": "Ovotesticular DSD Risk", "gene": "NR5A1",
            "CC": "Normal gonadal development",
            "CT": "Moderate risk of ovotesticular tissue",
            "TT": "Higher risk of DSD (ambiguous genitalia)"
        },
        # --- Turner/Klinefelter Detection (Chromosome Count Proxies) ---
        # Note: These are INDIRECT markers - true diagnosis requires karyotype
        "rs12218882": {
            "cat": "DSD", "type": "X-Chromosome Dosage (indirect)", "gene": "XIST",
            "AA": "Single X active (typical male or Turner syndrome)",
            "AG": "Potential mosaicism",
            "GG": "Two X chromosomes active (typical female or XXY)"
        },
        # --- BRAIN STRUCTURE & NEUROANATOMY ---
        "rs6265": {
            "cat": "Brain Anatomy", "type": "Hippocampal Volume (BDNF)", "gene": "BDNF",
            "GG": "Normal BDNF (larger hippocampus, better memory)",
            "AG": "Intermediate hippocampal volume",
            "AA": "Reduced BDNF (smaller hippocampus, memory challenges)"
        },
        "rs429358": {
            "cat": "Brain Anatomy", "type": "Brain Atrophy (ApoE4)", "gene": "APOE",
            "CC": "ApoE4/4 (Accelerated brain aging, smaller hippocampus)",
            "CT": "ApoE3/4 (Moderate atrophy risk)",
            "TT": "ApoE3/3 or ApoE2 (Normal brain aging)"
        },
        "rs1344706": {
            "cat": "Brain Anatomy", "type": "White Matter Integrity", "gene": "ZNF804A",
            "AA": "Altered white matter connectivity (schizophrenia risk)",
            "AG": "Intermediate connectivity",
            "GG": "Normal white matter structure"
        },
        "rs17070145": {
            "cat": "Brain Anatomy", "type": "Cortical Thickness", "gene": "KANSL1",
            "TT": "Thicker cortex (associated with intelligence)",
            "CT": "Intermediate cortical thickness",
            "CC": "Thinner cortex"
        },
        "rs11209026": {
            "cat": "Brain Anatomy", "type": "Gray Matter Volume", "gene": "IL23R",
            "GG": "Larger gray matter volume",
            "AG": "Intermediate",
            "AA": "Reduced gray matter (inflammation-related)"
        },
        "rs6330": {
            "cat": "Brain Anatomy", "type": "Amygdala Size", "gene": "NGF",
            "CC": "Larger amygdala (emotional processing)",
            "CT": "Intermediate size",
            "TT": "Smaller amygdala"
        },
        "rs2242446": {
            "cat": "Brain Anatomy", "type": "Ventricle Size", "gene": "MAPT",
            "AA": "Larger ventricles (more CSF space)",
            "AG": "Intermediate",
            "GG": "Smaller ventricles"
        },
        "rs4680": {
            "cat": "Brain Anatomy", "type": "Prefrontal Cortex Efficiency", "gene": "COMT",
            "AA": "Slower dopamine clearance (more efficient PFC, better memory)",
            "AG": "Intermediate",
            "GG": "Faster dopamine clearance (less efficient PFC under stress)"
        },
        "rs10784502": {
            "cat": "Brain Anatomy", "type": "Corpus Callosum Thickness", "gene": "PCDH11X",
            "TT": "Thicker corpus callosum (better inter-hemispheric communication)",
            "CT": "Intermediate",
            "CC": "Thinner corpus callosum"
        },
        "rs17512836": {
            "cat": "Brain Anatomy", "type": "Cerebellum Size", "gene": "CADM2",
            "CC": "Larger cerebellum (motor coordination)",
            "CT": "Intermediate",
            "TT": "Smaller cerebellum"
        },
        # --- SKULL & FACIAL STRUCTURE ---
        "rs1042713": {
            "cat": "Craniofacial", "type": "Facial Width", "gene": "ADRB2",
            "GG": "Wider facial structure",
            "AG": "Intermediate width",
            "AA": "Narrower facial structure"
        },
        "rs4648379": {
            "cat": "Craniofacial", "type": "Nose Shape (Bridge)", "gene": "DCHS2",
            "AA": "Higher/wider nasal bridge",
            "AG": "Intermediate",
            "GG": "Lower/narrower nasal bridge"
        },
        "rs7559271": {
            "cat": "Craniofacial", "type": "Nose Pointiness", "gene": "PAX3",
            "AA": "More pointed nose",
            "AG": "Intermediate",
            "GG": "Rounder/flatter nose tip"
        },
        "rs1229984": {
            "cat": "Craniofacial", "type": "Jaw Size/Prognathism", "gene": "ADH1B",
            "TT": "Larger/more prominent jaw",
            "CT": "Intermediate",
            "CC": "Smaller/recessed jaw"
        },
        "rs3827760": {
            "cat": "Craniofacial", "type": "Hair Thickness & Shovel Incisors", "gene": "EDAR",
            "AA": "Thick hair, shovel-shaped incisors (East Asian trait)",
            "AG": "Intermediate",
            "GG": "Thinner hair, blade-shaped incisors"
        },
        "rs1426654": {
            "cat": "Craniofacial", "type": "Facial Pigmentation", "gene": "SLC24A5",
            "AA": "Lighter skin/facial pigmentation",
            "AG": "Intermediate",
            "GG": "Darker skin/facial pigmentation"
        },
        "rs12821256": {
            "cat": "Craniofacial", "type": "Cheekbone Prominence", "gene": "KITLG",
            "CC": "More prominent cheekbones",
            "CT": "Intermediate",
            "TT": "Less prominent cheekbones"
        },
        "rs16891982": {
            "cat": "Craniofacial", "type": "Facial Freckles", "gene": "SLC45A2",
            "CC": "More freckling tendency",
            "CG": "Moderate",
            "GG": "Less freckling"
        },
        # --- SKELETAL & BODY PROPORTIONS ---
        "rs6060369": {
            "cat": "Body Structure", "type": "Limb Length Ratio", "gene": "ZBTB38",
            "AA": "Longer limbs relative to torso",
            "AG": "Intermediate proportions",
            "GG": "Shorter limbs relative to torso"
        },
        "rs314277": {
            "cat": "Body Structure", "type": "Sitting Height", "gene": "LIN28B",
            "TT": "Longer torso (higher sitting height)",
            "CT": "Intermediate",
            "CC": "Shorter torso (lower sitting height)"
        },
        "rs6570507": {
            "cat": "Body Structure", "type": "Shoulder Width", "gene": "GDF5",
            "GG": "Broader shoulders",
            "AG": "Intermediate",
            "AA": "Narrower shoulders"
        },
        "rs1815739": {
            "cat": "Body Structure", "type": "Muscle Bulk (ACTN3)", "gene": "ACTN3",
            "CC": "More muscle bulk potential",
            "CT": "Intermediate",
            "TT": "Leaner build (no alpha-actinin-3)"
        },
        "rs1800012": {
            "cat": "Body Structure", "type": "Bone Density", "gene": "COL1A1",
            "GG": "Higher bone density",
            "GT": "Intermediate",
            "TT": "Lower bone density (fracture risk)"
        },
        "rs2266788": {
            "cat": "Body Structure", "type": "Joint Flexibility", "gene": "COL5A1",
            "CC": "More flexible joints (hypermobility)",
            "CT": "Normal flexibility",
            "TT": "Less flexible joints"
        },
        # --- HAND & DIGIT RATIOS ---
        "rs314276": {
            "cat": "Body Structure", "type": "Digit Ratio (2D:4D)", "gene": "LIN28B",
            "CC": "Lower digit ratio (more prenatal testosterone)",
            "CT": "Intermediate",
            "TT": "Higher digit ratio (less prenatal testosterone)"
        },
        "rs314280": {
            "cat": "Body Structure", "type": "Hand Size", "gene": "HHIP",
            "TT": "Larger hands",
            "CT": "Intermediate",
            "CC": "Smaller hands"
        },
        # --- CARDIOVASCULAR ANATOMY ---
        "rs17367504": {
            "cat": "Cardiovascular", "type": "Heart Size", "gene": "MYRIP",
            "AA": "Larger heart (athlete's heart)",
            "AG": "Intermediate",
            "GG": "Smaller heart"
        },
        "rs1799983": {
            "cat": "Cardiovascular", "type": "Blood Vessel Elasticity", "gene": "NOS3",
            "GG": "More elastic vessels",
            "GT": "Intermediate",
            "TT": "Less elastic vessels (higher BP risk)"
        },
        # --- ORGAN SIZE/STRUCTURE ---
        "rs738409": {
            "cat": "Organ Anatomy", "type": "Liver Fat Storage", "gene": "PNPLA3",
            "GG": "High hepatic fat storage (fatty liver risk)",
            "CG": "Moderate storage",
            "CC": "Lower fat storage"
        },
        "rs2241766": {
            "cat": "Organ Anatomy", "type": "Visceral Fat Distribution", "gene": "ADIPOQ",
            "GG": "More visceral (organ) fat",
            "GT": "Intermediate",
            "TT": "Less visceral fat (more subcutaneous)"
        },
        "rs9939609": {
            "cat": "Organ Anatomy", "type": "Body Fat Distribution", "gene": "FTO",
            "AA": "Higher overall fat storage",
            "AT": "Intermediate",
            "TT": "Lower fat storage tendency"
        },
        # --- SENSORY ORGAN STRUCTURE ---
        "rs12913832": {
            "cat": "Sensory Organs", "type": "Iris Pigmentation Structure", "gene": "HERC2",
            "GG": "Less melanin (blue/light eyes)",
            "AG": "Intermediate pigmentation",
            "AA": "More melanin (brown eyes)"
        },
        "rs1042602": {
            "cat": "Sensory Organs", "type": "Retinal Pigmentation", "gene": "TYR",
            "AA": "Higher retinal pigmentation",
            "AG": "Intermediate",
            "GG": "Lower retinal pigmentation"
        },
        # --- LATERALIZATION & ASYMMETRY ---
        "rs7794745": {
            "cat": "Brain Anatomy", "type": "Brain Lateralization (Handedness)", "gene": "PCSK6",
            "TT": "More likely left-handed",
            "CT": "Intermediate/ambidextrous tendency",
            "CC": "More likely right-handed"
        },
        "rs199512": {
            "cat": "Brain Anatomy", "type": "Language Lateralization", "gene": "FOXP2",
            "GG": "Stronger left-hemisphere language dominance",
            "AG": "Intermediate lateralization",
            "AA": "More bilateral language processing"
        },
        # --- BRAIN CONNECTIVITY PATTERNS ---
        "rs6277": {
            "cat": "Brain Anatomy", "type": "Striatal Connectivity", "gene": "DRD2",
            "CC": "Higher striatal dopamine binding",
            "CT": "Intermediate",
            "TT": "Lower striatal binding"
        },
        "rs1006737": {
            "cat": "Brain Anatomy", "type": "Hippocampal-PFC Connectivity", "gene": "CACNA1C",
            "AA": "Altered connectivity (bipolar risk)",
            "AG": "Intermediate",
            "GG": "Normal connectivity"
        },
        # --- BASAL GANGLIA: Caudate & Putamen ---
        "rs6277": {
            "cat": "Brain Anatomy", "type": "Caudate Volume (DRD2)", "gene": "DRD2",
            "CC": "Larger caudate nucleus (higher D2 receptor density)",
            "CT": "Intermediate caudate volume",
            "TT": "Smaller caudate (lower D2 receptors, ADHD risk)"
        },
        "rs1076560": {
            "cat": "Brain Anatomy", "type": "Striatal Dopamine Synthesis", "gene": "DRD2",
            "TT": "Higher striatal dopamine synthesis (larger caudate/putamen)",
            "GT": "Intermediate",
            "GG": "Lower dopamine synthesis (smaller striatum)"
        },
        "rs4680": {
            "cat": "Brain Anatomy", "type": "Putamen Dopamine Clearance", "gene": "COMT",
            "AA": "Slow dopamine clearance (more putamen activity)",
            "AG": "Intermediate clearance",
            "GG": "Fast dopamine clearance (less putamen engagement)"
        },
        "rs6323": {
            "cat": "Brain Anatomy", "type": "Caudate-Putamen MAOA Activity", "gene": "MAOA",
            "TT": "Higher MAOA (faster dopamine breakdown in striatum)",
            "GT": "Intermediate",
            "GG": "Lower MAOA (more sustained striatal dopamine, impulsivity)"
        },
        "rs4532": {
            "cat": "Brain Anatomy", "type": "Striatal Volume (DAT1)", "gene": "SLC6A3",
            "GG": "Higher dopamine transporter (smaller striatum volume)",
            "AG": "Intermediate",
            "AA": "Lower DAT (larger caudate/putamen, ADHD protection)"
        },
        "rs1800497": {
            "cat": "Brain Anatomy", "type": "Putamen D2 Receptor Density", "gene": "ANKK1",
            "TT": "Significantly reduced D2 receptors (smaller putamen)",
            "CT": "Moderately reduced D2 (addiction vulnerability)",
            "CC": "Normal D2 receptor density"
        },
        "rs10770141": {
            "cat": "Brain Anatomy", "type": "Caudate Iron Accumulation", "gene": "HFE",
            "CC": "Higher iron in caudate (Parkinson's risk)",
            "CT": "Moderate iron accumulation",
            "TT": "Lower iron accumulation"
        },
        "rs356219": {
            "cat": "Brain Anatomy", "type": "Striatal Gray Matter Density", "gene": "SNCA",
            "GG": "Higher striatal density (better motor control)",
            "AG": "Intermediate",
            "AA": "Lower density (Parkinson's risk, alpha-synuclein)"
        },
        "rs2283265": {
            "cat": "Brain Anatomy", "type": "Putamen Shape/Size", "gene": "MAPT",
            "GG": "Larger putamen volume",
            "AG": "Intermediate",
            "AA": "Smaller putamen (tau-related atrophy risk)"
        },
        "rs17070145": {
            "cat": "Brain Anatomy", "type": "Caudate-Cortex Connectivity", "gene": "KANSL1",
            "TT": "Stronger caudate-frontal connectivity",
            "CT": "Intermediate connectivity",
            "CC": "Weaker connectivity (executive function challenges)"
        },
        # --- Basal Ganglia Function & Disease Risk ---
        "rs356165": {
            "cat": "Brain Anatomy", "type": "Striatal Neurodegeneration Risk", "gene": "SNCA",
            "AA": "Higher risk of striatal degeneration (Parkinson's)",
            "AG": "Moderate risk",
            "GG": "Lower risk"
        },
        "rs11724635": {
            "cat": "Brain Anatomy", "type": "Putamen Atrophy (Huntington's)", "gene": "HTT",
            "AA": "Associated with putamen volume loss",
            "AG": "Intermediate",
            "GG": "Typical putamen preservation"
        },
        "rs393152": {
            "cat": "Brain Anatomy", "type": "Caudate Calcification Risk", "gene": "SLC20A2",
            "GG": "Higher risk of basal ganglia calcification",
            "AG": "Moderate risk",
            "AA": "Lower risk (Fahr's disease protection)"
        },
        "rs34637584": {
            "cat": "Brain Anatomy", "type": "Striatal Dopamine Transporter", "gene": "SLC6A3",
            "GG": "More DAT in putamen (faster reuptake)",
            "AG": "Intermediate",
            "AA": "Less DAT (prolonged dopamine, tics/OCD risk)"
        },
        "rs6280": {
            "cat": "Brain Anatomy", "type": "Caudate D3 Receptors", "gene": "DRD3",
            "TT": "Higher D3 receptor density (addiction, schizophrenia risk)",
            "CT": "Intermediate",
            "CC": "Lower D3 density"
        },
        # --- Motor & Habit Circuitry ---
        "rs6265": {
            "cat": "Brain Anatomy", "type": "Striatal BDNF (Motor Learning)", "gene": "BDNF",
            "GG": "Higher BDNF in striatum (better motor learning)",
            "AG": "Intermediate",
            "AA": "Lower BDNF (slower motor skill acquisition)"
        },
        "rs4953481": {
            "cat": "Brain Anatomy", "type": "Putamen-Motor Cortex Loop", "gene": "COMT",
            "CC": "Faster motor cortex-putamen signaling",
            "CT": "Intermediate",
            "TT": "Slower signaling (fine motor challenges)"
        },
        # --- Reward Processing Structures ---
        "rs1800955": {
            "cat": "Brain Anatomy", "type": "Nucleus Accumbens Size", "gene": "DRD4",
            "CC": "Larger nucleus accumbens (reward-seeking)",
            "CT": "Intermediate",
            "TT": "Smaller accumbens (lower novelty-seeking)"
        },
        "rs2075650": {
            "cat": "Brain Anatomy", "type": "Ventral Striatum Activation", "gene": "ANKK1",
            "AA": "Higher ventral striatal response to reward",
            "AG": "Intermediate",
            "GG": "Lower reward response (anhedonia risk)"
        },
        # --- Globus Pallidus (adjacent structure) ---
        "rs11158026": {
            "cat": "Brain Anatomy", "type": "Globus Pallidus Volume", "gene": "GPR88",
            "TT": "Larger globus pallidus (motor gating)",
            "CT": "Intermediate",
            "CC": "Smaller pallidus (dystonia risk)"
        },
        "rs1800497": {
            "cat": "Brain Anatomy", "type": "Pallidal Iron Content", "gene": "ANKK1",
            "TT": "Higher iron in pallidum (movement disorder risk)",
            "CT": "Moderate iron",
            "CC": "Lower iron accumulation"
        },
        # --- Substantia Nigra (dopamine source for striatum) ---
        "rs356219": {
            "cat": "Brain Anatomy", "type": "Substantia Nigra Density", "gene": "SNCA",
            "GG": "Higher neuromelanin (more dopamine neurons)",
            "AG": "Intermediate",
            "AA": "Lower density (Parkinson's vulnerability)"
        },
        "rs11931074": {
            "cat": "Brain Anatomy", "type": "Substantia Nigra-Striatum Pathway", "gene": "LRRK2",
            "GG": "Normal nigrostriatal pathway",
            "GT": "Moderate pathway integrity",
            "TT": "Compromised pathway (Parkinson's risk)"
        },
        # --- LONGEVITY & AGING ---
        "rs2802292": {
            "cat": "Longevity", "type": "Exceptional Longevity (FOXO3)", "gene": "FOXO3",
            "GG": "Associated with exceptional longevity (100+ years)",
            "GT": "Moderate longevity advantage",
            "TT": "Typical lifespan"
        },
        "rs2802288": {
            "cat": "Longevity", "type": "Healthy Aging (FOXO3)", "gene": "FOXO3",
            "AA": "Strong longevity association",
            "AG": "Moderate advantage",
            "GG": "Typical aging"
        },
        "rs10507486": {
            "cat": "Longevity", "type": "Lifespan Extension (FOXO3)", "gene": "FOXO3",
            "TT": "Associated with longer lifespan",
            "CT": "Moderate benefit",
            "CC": "Typical lifespan"
        },
        "rs429358": {
            "cat": "Longevity", "type": "Cognitive Longevity (APOE)", "gene": "APOE",
            "TT": "ApoE2 (longevity allele, protection from Alzheimer's)",
            "CT": "ApoE3 (typical lifespan)",
            "CC": "ApoE4 (reduced longevity, Alzheimer's risk)"
        },
        "rs7412": {
            "cat": "Longevity", "type": "Cardiovascular Longevity (APOE)", "gene": "APOE",
            "TT": "ApoE2 (lower cholesterol, longer lifespan)",
            "CT": "Intermediate",
            "CC": "Higher cholesterol (reduced longevity)"
        },
        "rs4420638": {
            "cat": "Longevity", "type": "Centenarian Status", "gene": "APOC1/APOE",
            "GG": "Associated with living to 100+",
            "AG": "Moderate longevity",
            "AA": "Typical lifespan"
        },
        "rs1042522": {
            "cat": "Longevity", "type": "Cellular Longevity (p53)", "gene": "TP53",
            "CC": "Better DNA repair (longevity, lower cancer risk)",
            "CG": "Intermediate",
            "GG": "Less efficient DNA repair (shorter telomeres)"
        },
        "rs2736100": {
            "cat": "Longevity", "type": "Telomere Length (TERT)", "gene": "TERT",
            "CC": "Longer telomeres (cellular longevity)",
            "CT": "Intermediate telomere length",
            "TT": "Shorter telomeres (accelerated aging)"
        },
        "rs11125529": {
            "cat": "Longevity", "type": "Telomerase Activity", "gene": "TERC",
            "AA": "Higher telomerase (longer telomeres)",
            "AG": "Intermediate",
            "GG": "Lower telomerase (shorter telomeres)"
        },
        "rs10936599": {
            "cat": "Longevity", "type": "Extreme Longevity", "gene": "MTHFD1L",
            "CC": "Associated with living past 95",
            "CT": "Moderate longevity",
            "TT": "Typical lifespan"
        },
        "rs4673": {
            "cat": "Longevity", "type": "Aging Rate (PON1)", "gene": "PON1",
            "TT": "Slower aging (antioxidant protection)",
            "CT": "Intermediate aging rate",
            "CC": "Faster aging (oxidative stress)"
        },
        "rs7903146": {
            "cat": "Longevity", "type": "Metabolic Longevity (TCF7L2)", "gene": "TCF7L2",
            "CC": "Increased diabetes risk (reduced longevity)",
            "CT": "Moderate risk",
            "TT": "Lower diabetes risk (better longevity)"
        },
        "rs1801282": {
            "cat": "Longevity", "type": "Insulin Sensitivity & Lifespan", "gene": "PPARG",
            "GG": "Better insulin sensitivity (longevity)",
            "CG": "Intermediate",
            "CC": "Reduced insulin sensitivity (shorter lifespan)"
        },
        "rs1333049": {
            "cat": "Longevity", "type": "Cardiovascular Aging", "gene": "CDKN2B-AS1",
            "GG": "Higher cardiovascular disease risk (reduced lifespan)",
            "CG": "Moderate risk",
            "CC": "Lower CVD risk (better longevity)"
        },
        "rs7561528": {
            "cat": "Longevity", "type": "Frailty & Healthspan", "gene": "BIN1",
            "AA": "Lower frailty risk (better healthspan)",
            "AG": "Intermediate",
            "GG": "Higher frailty risk (reduced quality of life in old age)"
        },
        # --- Cellular Aging & Senescence ---
        "rs1800795": {
            "cat": "Longevity", "type": "Inflammation & Aging (IL6)", "gene": "IL6",
            "GG": "Higher IL-6 (chronic inflammation, faster aging)",
            "CG": "Moderate inflammation",
            "CC": "Lower inflammation (slower aging)"
        },
        "rs1800896": {
            "cat": "Longevity", "type": "Anti-Inflammatory Longevity", "gene": "IL10",
            "AA": "Higher IL-10 (anti-inflammatory, longevity)",
            "AG": "Intermediate",
            "GG": "Lower IL-10 (more inflammation)"
        },
        "rs662799": {
            "cat": "Longevity", "type": "HDL & Longevity", "gene": "APOA5",
            "TT": "Higher HDL (cardiovascular protection, longevity)",
            "CT": "Intermediate",
            "CC": "Lower HDL (reduced lifespan)"
        },
        "rs5882": {
            "cat": "Longevity", "type": "Cholesterol Efflux (Longevity)", "gene": "CETP",
            "AA": "Better cholesterol clearance (longevity)",
            "AG": "Intermediate",
            "GG": "Reduced clearance (atherosclerosis risk)"
        },
        # --- Autophagy & Cellular Cleanup ---
        "rs11549465": {
            "cat": "Longevity", "type": "Autophagy (Cellular Cleanup)", "gene": "ATG5",
            "CC": "Enhanced autophagy (cellular longevity)",
            "CT": "Intermediate",
            "TT": "Reduced autophagy (accelerated aging)"
        },
        "rs2073560": {
            "cat": "Longevity", "type": "mTOR Signaling (Aging)", "gene": "MTOR",
            "GG": "Lower mTOR activity (longevity, like caloric restriction)",
            "AG": "Intermediate",
            "AA": "Higher mTOR (faster aging, more growth)"
        },
        "rs10455872": {
            "cat": "Longevity", "type": "Sirtuin Activity (SIRT1)", "gene": "SIRT1",
            "AA": "Higher SIRT1 (longevity gene activation)",
            "AG": "Intermediate",
            "GG": "Lower SIRT1 (faster aging)"
        },
        # --- Mitochondrial Function & Energy ---
        "rs1800849": {
            "cat": "Longevity", "type": "Mitochondrial Biogenesis", "gene": "UCP2",
            "AA": "Higher mitochondrial efficiency (longevity)",
            "AG": "Intermediate",
            "GG": "Lower efficiency (metabolic aging)"
        },
        "rs4880": {
            "cat": "Longevity", "type": "Mitochondrial Antioxidant", "gene": "SOD2",
            "CC": "Better mitochondrial protection (longevity)",
            "CT": "Intermediate",
            "TT": "More oxidative damage (faster aging)"
        },
        "rs1061622": {
            "cat": "Longevity", "type": "Oxidative Stress Response", "gene": "TNFRSF1B",
            "TT": "Better stress response (longevity)",
            "GT": "Intermediate",
            "GG": "Higher oxidative stress (accelerated aging)"
        },
        # --- Growth Hormone & IGF-1 (Longevity Paradox) ---
        "rs35767": {
            "cat": "Longevity", "type": "IGF-1 Levels (Growth vs Longevity)", "gene": "IGF1",
            "TT": "Higher IGF-1 (more growth, shorter lifespan)",
            "CT": "Intermediate",
            "CC": "Lower IGF-1 (slower growth, longer lifespan)"
        },
        "rs6214": {
            "cat": "Longevity", "type": "IGF-1 Receptor Sensitivity", "gene": "IGF1R",
            "AA": "Reduced IGF-1 signaling (longevity)",
            "AG": "Intermediate",
            "GG": "Higher IGF-1 signaling (growth, shorter lifespan)"
        },
        "rs1520220": {
            "cat": "Longevity", "type": "Growth Hormone Longevity", "gene": "GH1",
            "CC": "Lower GH (associated with longevity)",
            "CT": "Intermediate",
            "TT": "Higher GH (growth, cancer risk)"
        },
        # --- Stress Resistance ---
        "rs1799983": {
            "cat": "Longevity", "type": "Nitric Oxide & Vascular Aging", "gene": "NOS3",
            "GG": "Better vascular health (longevity)",
            "GT": "Intermediate",
            "TT": "Reduced NO production (faster vascular aging)"
        },
        "rs662": {
            "cat": "Longevity", "type": "Antioxidant Defense (PON1)", "gene": "PON1",
            "AA": "Higher paraoxonase (better antioxidant defense)",
            "AG": "Intermediate",
            "GG": "Lower antioxidant capacity"
        },
        "rs1801133": {
            "cat": "Longevity", "type": "Homocysteine & Longevity (MTHFR)", "gene": "MTHFR",
            "CC": "Normal homocysteine (better cardiovascular longevity)",
            "CT": "Elevated homocysteine (moderate risk)",
            "TT": "High homocysteine (cardiovascular aging)"
        },
        # --- Cellular Senescence Markers ---
        "rs2811712": {
            "cat": "Longevity", "type": "Senescent Cell Clearance", "gene": "CDKN2A",
            "TT": "Better senescent cell clearance",
            "CT": "Intermediate",
            "CC": "Accumulation of senescent cells (aging)"
        },
        "rs10757278": {
            "cat": "Longevity", "type": "Age-Related Disease Cluster", "gene": "CDKN2B",
            "AA": "Higher risk of multiple age-related diseases",
            "AG": "Moderate risk",
            "GG": "Lower risk (better healthspan)"
        },
        # --- MILK PROTEIN ALLERGIES (Casein, Whey, Beta-Lactoglobulin) ---
        "rs7216389": {
            "cat": "Food Allergies", "type": "Casein Protein Allergy Risk", "gene": "HLA-DQB1",
            "TT": "Higher risk of casein protein allergy",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        "rs2187668": {
            "cat": "Food Allergies", "type": "Milk Protein Sensitivity", "gene": "HLA-DQA1",
            "AA": "Increased milk protein allergy risk",
            "AG": "Moderate sensitivity",
            "GG": "Lower risk"
        },
        "rs3135388": {
            "cat": "Food Allergies", "type": "Alpha-Casein Allergy", "gene": "HLA-DRB1",
            "CC": "Higher α-casein IgE response",
            "CT": "Moderate response",
            "TT": "Lower allergic response"
        },
        "rs9275596": {
            "cat": "Food Allergies", "type": "Beta-Casein Sensitivity", "gene": "HLA-DQB1",
            "GG": "Higher β-casein allergy risk (A1 beta-casein sensitivity)",
            "AG": "Moderate risk",
            "AA": "Lower risk"
        },
        "rs2395182": {
            "cat": "Food Allergies", "type": "Whey Protein Allergy", "gene": "HLA-DRA",
            "TT": "Higher whey protein IgE response",
            "CT": "Moderate response",
            "CC": "Lower whey allergy risk"
        },
        "rs7775228": {
            "cat": "Food Allergies", "type": "Beta-Lactoglobulin Allergy", "gene": "HLA-DQA1",
            "CC": "Higher β-lactoglobulin allergy",
            "CT": "Moderate risk",
            "TT": "Lower risk"
        },
        "rs2395185": {
            "cat": "Food Allergies", "type": "General Milk Allergy", "gene": "HLA-DRB1",
            "AA": "Higher overall milk protein allergy risk",
            "AG": "Moderate risk",
            "GG": "Lower risk"
        },
        # --- A1 vs A2 Beta-Casein Tolerance ---
        "rs43674917": {
            "cat": "Food Allergies", "type": "A1 Beta-Casein Intolerance", "gene": "CSN2",
            "AA": "A1/A1 casein (may cause digestive issues/inflammation)",
            "AG": "A1/A2 casein (mixed)",
            "GG": "A2/A2 casein (better tolerance)"
        },
        # --- IgE-Mediated Food Allergy Markers ---
        "rs324011": {
            "cat": "Food Allergies", "type": "IgE Production (Food Allergies)", "gene": "FCER1A",
            "TT": "Higher IgE response to food proteins",
            "CT": "Moderate IgE response",
            "CC": "Lower IgE-mediated allergy risk"
        },
        "rs2427837": {
            "cat": "Food Allergies", "type": "Mast Cell Degranulation", "gene": "IL13",
            "CC": "Higher mast cell reactivity (severe allergic reactions)",
            "CT": "Moderate reactivity",
            "TT": "Lower mast cell response"
        },
        "rs20541": {
            "cat": "Food Allergies", "type": "Allergic Inflammation (IL13)", "gene": "IL13",
            "GG": "Higher allergic inflammation to proteins",
            "AG": "Moderate inflammation",
            "AA": "Lower allergic response"
        },
        # --- Gut Permeability & Protein Absorption ---
        "rs2066844": {
            "cat": "Food Allergies", "type": "Gut Barrier Integrity (NOD2)", "gene": "NOD2",
            "TT": "Compromised gut barrier (protein leakage, allergy risk)",
            "CT": "Moderate barrier function",
            "CC": "Normal gut barrier"
        },
        "rs2241880": {
            "cat": "Food Allergies", "type": "Protein Antigen Processing", "gene": "ATG16L1",
            "GG": "Impaired protein breakdown (higher allergy risk)",
            "AG": "Moderate processing",
            "AA": "Normal protein processing"
        },
        # --- Eosinophilic Response (Non-IgE Allergy) ---
        "rs1295686": {
            "cat": "Food Allergies", "type": "Eosinophilic Esophagitis Risk", "gene": "TSLP",
            "TT": "Higher risk (eosinophilic response to milk proteins)",
            "CT": "Moderate risk",
            "CC": "Lower risk"
        },
        "rs3806933": {
            "cat": "Food Allergies", "type": "Eosinophil Activation", "gene": "CAPN14",
            "AA": "Higher eosinophilic inflammation (casein sensitivity)",
            "AG": "Moderate activation",
            "GG": "Lower eosinophil response"
        },
        # --- Related Dairy Protein Sensitivities ---
        "rs601338": {
            "cat": "Food Allergies", "type": "Milk Oligosaccharide Intolerance", "gene": "FUT2",
            "AA": "Non-secretor (better milk sugar/protein tolerance)",
            "AG": "Secretor (moderate tolerance)",
            "GG": "Secretor (may have milk protein issues)"
        },
        # --- Cross-Reactive Protein Allergies ---
        "rs7192": {
            "cat": "Food Allergies", "type": "Cross-Reactive Protein Allergy", "gene": "HLA-DQB1",
            "TT": "Higher risk (casein may cross-react with other proteins)",
            "CT": "Moderate cross-reactivity",
            "CC": "Lower cross-reactive risk"
        },
        # --- Specific Casein Fraction Sensitivities ---
        "rs1143634": {
            "cat": "Food Allergies", "type": "Kappa-Casein Sensitivity", "gene": "IL1B",
            "TT": "Higher κ-casein inflammatory response",
            "CT": "Moderate response",
            "CC": "Lower sensitivity to κ-casein"
        },
        # --- Jewish Ancestry Markers ---
        "rs10903129": {
            "cat": "Genealogy", "type": "Ashkenazi Jewish Ancestry", "gene": "HERC2",
            "AA": "Strong Ashkenazi Jewish marker (Central/Eastern European Jews)",
            "AG": "Possible Ashkenazi ancestry",
            "GG": "Not associated with Ashkenazi ancestry"
        },
        "rs1800902": {
            "cat": "Genealogy", "type": "Ashkenazi Jewish Founder Effect", "gene": "NOD2",
            "GG": "Ashkenazi founder mutation (higher Crohn's disease risk)",
            "AG": "Carrier of Ashkenazi variant",
            "AA": "Typical variant"
        },
        "rs1801133": {
            "cat": "Genealogy", "type": "Jewish Mediterranean Origin", "gene": "MTHFR",
            "TT": "Common in Mediterranean Jewish populations (Sephardic/Mizrahi)",
            "CT": "Intermediate",
            "CC": "Less common in Jewish populations"
        },
        "rs4988235": {
            "cat": "Genealogy", "type": "Lactase Persistence (Jewish)", "gene": "MCM6",
            "CC": "Typical for Jewish populations (lactose intolerance)",
            "CT": "Mixed ancestry or Ashkenazi with European admixture",
            "TT": "Rare in traditional Jewish populations"
        },
        "rs174570": {
            "cat": "Genealogy", "type": "Middle Eastern Jewish Origin", "gene": "FADS2",
            "TT": "Associated with Middle Eastern/Mizrahi Jewish ancestry",
            "CT": "Mixed ancestry",
            "CC": "More common in European populations"
        },
        "rs1805007": {
            "cat": "Genealogy", "type": "Ashkenazi Red Hair Variant", "gene": "MC1R",
            "TT": "Red hair variant common in Ashkenazi Jews",
            "CT": "Carrier",
            "CC": "Typical"
        },
        "rs429358": {
            "cat": "Genealogy", "type": "ApoE4 Jewish Frequency", "gene": "APOE",
            "CC": "ApoE4 (higher frequency in Ashkenazi Jews)",
            "CT": "ApoE3/4",
            "TT": "ApoE2/3 (less common in Jewish populations)"
        },
        
        # --- Ashkenazi Genetic Disease Carrier Status ---
        "rs28897696": {
            "cat": "Clinical", "type": "Tay-Sachs Disease Carrier (Ashkenazi)", "gene": "HEXA",
            "AA": "Carrier for Tay-Sachs (1 in 30 Ashkenazi Jews)",
            "AG": "Possible carrier - genetic counseling recommended",
            "GG": "Not a carrier for this variant"
        },
        "rs121909211": {
            "cat": "Clinical", "type": "Gaucher Disease (Ashkenazi)", "gene": "GBA",
            "AA": "Carrier for Gaucher disease (1 in 15 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier for this variant"
        },
        "rs28934576": {
            "cat": "Clinical", "type": "Familial Dysautonomia (Ashkenazi)", "gene": "IKBKAP",
            "TT": "Carrier for FD (1 in 30 Ashkenazi Jews)",
            "CT": "Possible carrier",
            "CC": "Not a carrier"
        },
        "rs74315452": {
            "cat": "Clinical", "type": "Canavan Disease (Ashkenazi)", "gene": "ASPA",
            "AA": "Carrier for Canavan disease (1 in 40 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier for this variant"
        },
        "rs121908437": {
            "cat": "Clinical", "type": "Bloom Syndrome (Ashkenazi)", "gene": "BLM",
            "AA": "Carrier for Bloom syndrome (1 in 100 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier"
        },
        "rs28933981": {
            "cat": "Clinical", "type": "Fanconi Anemia Type C (Ashkenazi)", "gene": "FANCC",
            "AA": "Carrier (1 in 89 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier"
        },
        "rs137852986": {
            "cat": "Clinical", "type": "Niemann-Pick Disease Type A (Ashkenazi)", "gene": "SMPD1",
            "AA": "Carrier (1 in 90 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier"
        },
        "rs28941770": {
            "cat": "Clinical", "type": "Mucolipidosis Type IV (Ashkenazi)", "gene": "MCOLN1",
            "AA": "Carrier (1 in 127 Ashkenazi Jews)",
            "AG": "Possible carrier",
            "GG": "Not a carrier"
        },
        
        # --- BRCA1/BRCA2 Ashkenazi Founder Mutations ---
        "rs80357906": {
            "cat": "Clinical", "type": "BRCA1 185delAG (Ashkenazi Founder)", "gene": "BRCA1",
            "DI": "Carrier of 185delAG mutation (1 in 40 Ashkenazi Jews)",
            "II": "Not a carrier",
            "--": "Not detected"
        },
        "rs80357914": {
            "cat": "Clinical", "type": "BRCA1 5382insC (Ashkenazi Founder)", "gene": "BRCA1",
            "DI": "Carrier of 5382insC mutation (1 in 40 Ashkenazi Jews)",
            "II": "Not a carrier",
            "--": "Not detected"
        },
        "rs80359550": {
            "cat": "Clinical", "type": "BRCA2 6174delT (Ashkenazi Founder)", "gene": "BRCA2",
            "DI": "Carrier of 6174delT mutation (1 in 40 Ashkenazi Jews)",
            "II": "Not a carrier",
            "--": "Not detected"
        },
        
        # --- Sephardic Jewish Markers ---
        "rs1805007": {
            "cat": "Genealogy", "type": "Sephardic Jewish Marker", "gene": "MC1R",
            "CT": "Associated with Sephardic Jewish ancestry (Mediterranean/Iberian)",
            "TT": "Strong Sephardic marker",
            "CC": "Less common in Sephardic populations"
        },
        "rs1799990": {
            "cat": "Genealogy", "type": "North African Jewish (Sephardic/Mizrahi)", "gene": "FTO",
            "AA": "Common in North African Jewish populations",
            "AT": "Mixed Mediterranean ancestry",
            "TT": "Less common in Jewish populations"
        },
        
        # --- Cohen Modal Haplotype (Paternal Priestly Line) ---
        "rs2032597": {
            "cat": "Genealogy", "type": "Cohen Modal Haplotype (Y-DNA)", "gene": "Y chromosome",
            "TT": "Associated with Cohen Modal Haplotype (Jewish priestly lineage)",
            "CT": "Possible Cohen ancestry",
            "CC": "Not associated with CMH"
        }
    }
    @staticmethod
    def predict_all(snps: List['SNP']) -> Dict[str, any]:
        # Normalize genotypes to uppercase for comparison
        user_data = {s.rsid: s.genotype.upper() for s in snps}
        results = {}
        
        for rsid, info in TraitPredictor.TRAIT_SNPS.items():
            if rsid in user_data:
                gt = user_data[rsid]
                results[info['type']] = {
                    "prediction": info.get(gt, "Unknown Genotype"),
                    "rsid": rsid,
                    "gene": info['gene'],
                    "genotype": gt
                }
        return results
class DNAAnalyzer:
    Y_CHROMOSOME_ALIASES = {'Y', '24'}
    MT_CHROMOSOME_ALIASES = {'MT', 'M', '25', '26'}
    DEFAULT_LINEAGE_PANEL = {
        "version": "1.0",
        "notes": [
            "Best-effort only: marker coverage in consumer arrays is incomplete.",
            "Y markers sourced from ISOGG marker mappings (major backbone examples).",
            "mtDNA markers are conservative starter motifs for broad clades only."
        ],
        "y": [
            {
                "name": "E1a-M132",
                "markers": [{"rsid": "rs2032617", "derived": "T"}],
                "description": "Indicative Y backbone marker (major branch)."
            },
            {
                "name": "I-M170",
                "markers": [{"rsid": "rs2032597", "derived": "C"}],
                "description": "Indicative Y backbone marker (major branch)."
            },
            {
                "name": "J-P209",
                "markers": [{"rsid": "rs17315835", "derived": "C"}],
                "description": "Indicative Y backbone marker (major branch)."
            },
            {
                "name": "J2-M172",
                "markers": [{"rsid": "rs2032604", "derived": "G"}],
                "description": "Indicative Y sub-branch marker."
            },
            {
                "name": "R-M207",
                "markers": [{"rsid": "rs2032658", "derived": "G"}],
                "description": "Indicative Y backbone marker (major branch)."
            },
            {
                "name": "R1a-M420",
                "markers": [{"rsid": "rs17250535", "derived": "A"}],
                "description": "Indicative Y sub-branch marker."
            },
            {
                "name": "R1b-M343",
                "markers": [{"rsid": "rs9786184", "derived": "A"}],
                "description": "Indicative Y sub-branch marker."
            },
            {
                "name": "T-M184",
                "markers": [{"rsid": "rs20320", "derived": "A"}],
                "description": "Indicative Y backbone marker (major branch)."
            }
        ],
        "mt": [
            {
                "name": "H (mtDNA)",
                "markers": [{"position": 7028, "derived": "C"}],
                "description": "Broad mtDNA clade motif (conservative single-marker signal)."
            },
            {
                "name": "U (mtDNA)",
                "markers": [
                    {"position": 11467, "derived": "G"},
                    {"position": 12308, "derived": "G"},
                    {"position": 12372, "derived": "A"}
                ],
                "description": "Broad mtDNA clade motif (multi-marker support preferred)."
            }
        ]
    }
        
    def __init__(self, db_path: Optional[str] = None, use_online: bool = True, verify_ssl: bool = True):
        self.db = VariantDatabase(db_path, use_online, verify_ssl)
        self.identifier = DNAFileIdentifier()
        self.snps: List[SNP] = []
        self.results: List[Tuple[SNP, VariantInfo]] = []
        self.detected_format: Optional[FormatDetectionResult] = None
    
    def load_dna_file(self, filepath: str):
        """Load and parse DNA data file with automatic format detection"""
        print(f"Detecting file format...")
        self.detected_format = self.identifier.identify(filepath)
        
        print(f"\n{'='*60}")
        print(f"Format Detection Results:")
        print(f"{'='*60}")
        print(f"Detected Format: {self.detected_format.format.value}")
        print(f"Confidence: {self.detected_format.confidence * 100:.1f}%")
        print(f"\nFirst few lines of file:")
        for i, line in enumerate(self.detected_format.sample_lines, 1):
            print(f"  {i}: {line[:80]}")
        print(f"\nRecommendations:")
        for rec in self.detected_format.recommendations:
            print(f"  - {rec}")
        print(f"{'='*60}\n")
        
        if self.detected_format.confidence < 0.5:
            print("WARNING: Low confidence in format detection!")
            response = input("Continue anyway? (y/n): ")
            if response.lower() != 'y':
                raise ValueError("Analysis cancelled by user")
        
        print(f"Loading DNA data from {filepath}...")
        
        # Parse based on detected format
        if self.detected_format.format == FileFormat.TWENTYTHREE_ANDME:
            self.snps = DNAParser.parse_23andme(filepath)
        elif self.detected_format.format == FileFormat.ANCESTRY_DNA:
            self.snps = DNAParser.parse_ancestry(filepath)
        elif self.detected_format.format == FileFormat.MY_HERITAGE:
            self.snps = DNAParser.parse_myheritage(filepath)
        elif self.detected_format.format == FileFormat.FAMILY_TREE_DNA:
            self.snps = DNAParser.parse_myheritage(filepath)  # Similar format
        elif self.detected_format.format == FileFormat.VCF:
            self.snps = DNAParser.parse_vcf(filepath)
        else:
            raise ValueError(f"Unsupported format: {self.detected_format.format.value}")
        
        print(f"Successfully loaded {len(self.snps)} SNPs\n")
    

    def run_genealogy_check(self):
        """Analyze markers for genealogical origin and haplogroups"""
        print("\n" + "=" * 60)
        print("📜  GENEALOGICAL ORIGIN REPORT")
        print("=" * 60)
        
        results = TraitPredictor.predict_all(self.snps)
        genealogy = results.get('Genealogy', [])
        
        if not genealogy:
            print("  No specific ancestry informative markers found.")
        else:
            for g in genealogy:
                print(f"● {g['type']}:")
                print(f"  Result: {g['prediction']}")
                print(f"  Marker: {g['marker']}")
                print("-" * 40)

        # Note on Haplogroups
        print("\nHaplogroup Note:")
        print("To determine your specific Paternal (Y) or Maternal (mt) haplogroup,")
        print("this script requires specific Y-chromosome or Mitochondrial SNPs.")
        print("Most standard 23andMe/Ancestry files include these at the end.")
        print("=" * 60 + "\n")

    @staticmethod
    def _is_missing_genotype(genotype: str) -> bool:
        """Return True when a genotype is missing/no-call."""
        if genotype is None:
            return True
        gt = genotype.strip().upper()
        return gt in {'', '--', '00', 'NN', 'N', '.', './.', '.|.'}

    def _normalize_chromosome(self, chromosome: str) -> str:
        """Normalize chromosome labels across different vendors/formats."""
        if chromosome is None:
            return ''

        chrom = str(chromosome).strip().upper()
        if chrom.startswith('CHR'):
            chrom = chrom[3:]

        if chrom in self.Y_CHROMOSOME_ALIASES:
            return 'Y'
        if chrom in self.MT_CHROMOSOME_ALIASES:
            return 'MT'
        return chrom

    def extract_lineage_markers(self) -> Dict[str, List[SNP]]:
        """Extract Y-DNA and mtDNA markers from loaded SNPs."""
        y_markers: List[SNP] = []
        mt_markers: List[SNP] = []

        for snp in self.snps:
            chrom = self._normalize_chromosome(snp.chromosome)
            if chrom == 'Y':
                y_markers.append(snp)
            elif chrom == 'MT':
                mt_markers.append(snp)

        y_callable = [s for s in y_markers if not self._is_missing_genotype(s.genotype)]
        mt_callable = [s for s in mt_markers if not self._is_missing_genotype(s.genotype)]

        return {
            'y_markers': y_markers,
            'mt_markers': mt_markers,
            'y_callable': y_callable,
            'mt_callable': mt_callable
        }

    @staticmethod
    def _print_lineage_preview(markers: List[SNP], label: str, limit: int = 8):
        """Print a small preview of extracted lineage markers."""
        if not markers:
            print(f"  {label}: no callable markers to preview.")
            return

        preview = markers[:limit]
        preview_text = ", ".join(f"{s.rsid}={s.genotype}" for s in preview)
        extra = len(markers) - len(preview)
        if extra > 0:
            preview_text += f", ... (+{extra} more)"
        print(f"  {label} preview: {preview_text}")

    @staticmethod
    def _alleles_from_genotype(genotype: str) -> List[str]:
        """Extract nucleotide alleles from genotype text."""
        if genotype is None:
            return []

        gt = genotype.strip().upper()
        if not gt:
            return []

        return re.findall(r'[ACGTID]', gt)

    def _genotype_has_derived(self, genotype: str, derived: str) -> bool:
        """Check whether genotype contains the expected derived allele."""
        if self._is_missing_genotype(genotype):
            return False

        derived = (derived or '').strip().upper()
        if not derived:
            return False

        return derived in self._alleles_from_genotype(genotype)

    def _load_lineage_panel(self, panel_path: Optional[str] = None) -> Dict[str, Any]:
        """Load lineage panel JSON, falling back to default bundled panel."""
        panel = deepcopy(self.DEFAULT_LINEAGE_PANEL)
        if not panel_path:
            return panel

        try:
            with open(panel_path, 'r', encoding='utf-8') as f:
                loaded = json.load(f)
            if not isinstance(loaded, dict):
                raise ValueError("Lineage panel must be a JSON object")

            loaded.setdefault("y", [])
            loaded.setdefault("mt", [])
            if not isinstance(loaded["y"], list) or not isinstance(loaded["mt"], list):
                raise ValueError("Panel keys 'y' and 'mt' must be arrays")
            return loaded
        except Exception as e:
            print(f"\nWarning: Could not load lineage panel '{panel_path}': {e}")
            print("Falling back to built-in starter lineage panel.\n")
            return panel

    def _build_lineage_lookup(self, markers: List[SNP]) -> Dict[str, Any]:
        """Build lookup maps for fast rule matching by rsid and position."""
        by_id: Dict[str, SNP] = {}
        by_pos: Dict[int, SNP] = {}

        for snp in markers:
            if self._is_missing_genotype(snp.genotype):
                continue

            rsid_key = (snp.rsid or '').strip().lower()
            if rsid_key:
                by_id[rsid_key] = snp

            if isinstance(snp.position, int):
                by_pos[snp.position] = snp

        return {"by_id": by_id, "by_pos": by_pos}

    def _evaluate_lineage_candidate(self, candidate: Dict[str, Any], lookup: Dict[str, Any]) -> Optional[Dict[str, Any]]:
        """Score a single haplogroup candidate against available markers."""
        markers = candidate.get("markers", [])
        if not markers:
            return None

        matched = []
        conflicting = []
        missing = []

        for marker in markers:
            target = None

            rsid = marker.get("rsid")
            position = marker.get("position")
            derived = marker.get("derived", "")

            if rsid:
                target = lookup["by_id"].get(str(rsid).strip().lower())
            elif position is not None:
                try:
                    pos_int = int(position)
                    target = lookup["by_pos"].get(pos_int)
                except (TypeError, ValueError):
                    target = None

            if target is None:
                missing.append(marker)
                continue

            if derived:
                if self._genotype_has_derived(target.genotype, derived):
                    matched.append({"marker": marker, "snp": target})
                else:
                    conflicting.append({"marker": marker, "snp": target})
            else:
                matched.append({"marker": marker, "snp": target})

        marker_count = len(markers)
        tested = len(matched) + len(conflicting)

        if tested == 0:
            return None

        support_ratio = len(matched) / tested
        coverage_ratio = tested / marker_count if marker_count > 0 else 0.0
        conflict_ratio = len(conflicting) / tested
        raw_score = (0.60 * support_ratio) + (0.40 * coverage_ratio) - (0.35 * conflict_ratio)
        raw_score = max(0.0, min(1.0, raw_score))

        if tested >= 3 and support_ratio >= 0.85 and conflict_ratio == 0:
            confidence = "high"
        elif tested >= 2 and support_ratio >= 0.65:
            confidence = "medium"
        else:
            confidence = "low"

        support_text = [f"{item['snp'].rsid}:{item['snp'].genotype}" for item in matched]
        conflict_text = [f"{item['snp'].rsid}:{item['snp'].genotype}" for item in conflicting]

        if not matched:
            return None

        return {
            "name": candidate.get("name", "Unknown"),
            "description": candidate.get("description", ""),
            "score": raw_score,
            "confidence": confidence,
            "tested": tested,
            "marker_count": marker_count,
            "support_count": len(matched),
            "conflict_count": len(conflicting),
            "support_markers": support_text,
            "conflict_markers": conflict_text
        }

    def infer_haplogroups_best_effort(self, panel_path: Optional[str] = None) -> Dict[str, Any]:
        """Best-effort Y/mt haplogroup inference with confidence scoring."""
        lineage = self.extract_lineage_markers()
        panel = self._load_lineage_panel(panel_path)

        y_lookup = self._build_lineage_lookup(lineage["y_callable"])
        mt_lookup = self._build_lineage_lookup(lineage["mt_callable"])

        y_candidates = []
        for candidate in panel.get("y", []):
            scored = self._evaluate_lineage_candidate(candidate, y_lookup)
            if scored:
                y_candidates.append(scored)

        mt_candidates = []
        for candidate in panel.get("mt", []):
            scored = self._evaluate_lineage_candidate(candidate, mt_lookup)
            if scored:
                mt_candidates.append(scored)

        y_candidates.sort(key=lambda x: x["score"], reverse=True)
        mt_candidates.sort(key=lambda x: x["score"], reverse=True)

        return {
            "panel_version": panel.get("version", "unknown"),
            "lineage_counts": {
                "y_total": len(lineage["y_markers"]),
                "y_callable": len(lineage["y_callable"]),
                "mt_total": len(lineage["mt_markers"]),
                "mt_callable": len(lineage["mt_callable"])
            },
            "y_candidates": y_candidates,
            "mt_candidates": mt_candidates
        }

    def print_haplogroup_inference(self, panel_path: Optional[str] = None):
        """Print best-effort haplogroup calls with confidence levels."""
        inference = self.infer_haplogroups_best_effort(panel_path=panel_path)

        print("\n--- BEST-EFFORT HAPLOGROUP INFERENCE ---")
        print(f"  Panel version: {inference['panel_version']}")
        print("  Confidence scale: high / medium / low")

        for lineage_key, label in [("y_candidates", "Paternal Y-DNA"), ("mt_candidates", "Maternal mtDNA")]:
            candidates = inference[lineage_key]
            if not candidates:
                print(f"  {label}: no supported candidate from currently available markers.")
                continue

            top = candidates[0]
            print(f"  {label}: {top['name']}  | confidence={top['confidence']}  | score={top['score']:.2f}")
            if top["support_markers"]:
                print(f"    supporting markers: {', '.join(top['support_markers'][:6])}")
            if top["conflict_markers"]:
                print(f"    conflicting markers: {', '.join(top['conflict_markers'][:4])}")

            if len(candidates) > 1:
                alt = candidates[1]
                if alt["score"] >= max(0.35, top["score"] - 0.12):
                    print(f"    alternate signal: {alt['name']} (score={alt['score']:.2f}, confidence={alt['confidence']})")

        print("  Note: This is probabilistic inference, not a clinical or genealogical certification.")

    def extract_haplogroups(self, panel_path: Optional[str] = None):
        """Run Y-DNA/mtDNA extraction and provide a concise lineage summary."""
        lineage = self.extract_lineage_markers()
        y_markers = lineage['y_markers']
        mt_markers = lineage['mt_markers']
        y_callable = lineage['y_callable']
        mt_callable = lineage['mt_callable']
        
        print("\n--- LINEAGE & HAPLOGROUPS ---")
        
        if y_markers:
            call_rate = (len(y_callable) / len(y_markers)) * 100
            print(f"  Paternal (Y-DNA): {len(y_callable)}/{len(y_markers)} callable markers ({call_rate:.1f}% call rate).")
            if len(y_callable) >= 50:
                print("  Conclusion: Y-chromosomal coverage detected (often indicates XY sample).")
            elif len(y_callable) > 0:
                print("  Conclusion: Limited Y coverage detected (possible partial panel or low depth).")
            else:
                print("  Conclusion: No callable Y markers in extracted data.")
        else:
            print("  Paternal (Y-DNA): no Y-chromosome markers found in file.")
            
        if mt_markers:
            mt_call_rate = (len(mt_callable) / len(mt_markers)) * 100
            print(f"  Maternal (mtDNA): {len(mt_callable)}/{len(mt_markers)} callable markers ({mt_call_rate:.1f}% call rate).")
            print("  Status: Mitochondrial markers detected (maternal lineage data available).")
        else:
            print("  Maternal (mtDNA): no mitochondrial markers found in file.")

        self._print_lineage_preview(y_callable, "Y-DNA")
        self._print_lineage_preview(mt_callable, "mtDNA")
        self.print_haplogroup_inference(panel_path=panel_path)
            
    def run_genealogy_summary(self, results):
            """A simple summary of continental signals found"""
            scores = {"European": 0, "Asian/Native Am": 0, "African": 0, "Total": 0}
            
            # Logic to increment scores based on results found
            # (e.g., if 'rs3827760' is 'AA', add to 'Asian/Native Am')
            
            print("\n" + "-" * 30)
            print("🌍 CONTINENTAL SIGNAL SUMMARY")
            print("-" * 30)
            # Display basic presence/absence of major signals
    
    def predict_traits(self):
        """Run trait predictions like eye color"""
        print("Predicting physical traits...")
        results = TraitPredictor.predict_all(self.snps)
        
        # Extract eye color prediction
        eye_color_data = results.get('Eye Color', {})
        
        if eye_color_data:
            return {
                'prediction': eye_color_data.get('prediction', 'Unknown'),
                'markers_found': [
                    {
                        'rsid': eye_color_data.get('rsid', 'N/A'),
                        'gene': eye_color_data.get('gene', 'N/A'),
                        'genotype': eye_color_data.get('genotype', 'N/A'),
                        'note': eye_color_data.get('prediction', 'Unknown')
                    }
                ]
            }
        else:
            return {
                'prediction': 'Unable to determine',
                'markers_found': []
            }

    def predict_blood_group(self, results):
        """Combines multiple SNPs to predict a single ABO/Rh blood group"""
        # Extract blood-related traits from the flat results dictionary
        o_marker = ""
        ab_marker = ""
        rh_marker = ""
        
        for trait_name, data in results.items():
            if 'O Marker' in trait_name:
                o_marker = data['prediction']
            elif 'A/B Marker' in trait_name:
                ab_marker = data['prediction']
            elif 'Rh Factor' in trait_name:
                rh_marker = data['prediction']
        
        # Determine ABO
        if "Type O" in o_marker:
            base = "🅾️  O"
        elif "Type AB" in ab_marker:
            base = "🆎 AB"
        elif "Type A" in ab_marker:
            base = "🅰️  A"
        elif "Type B" in ab_marker:
            base = "🅱️  B"
        else:
            base = "Unknown"
        
        # Determine Rh
        if "Positive" in rh_marker:
            rh = "+"
        elif "Negative" in rh_marker:
            rh = "-"
        else:
            rh = "?"
        
        return f"{base}{rh}" if base != "Unknown" else "🩸 Inconclusive"
        
    def run_trait_check(self, trait_filter=None, lineage_panel_path: Optional[str] = None):
        """Dedicated execution path for all physical trait predictions"""
        print("\n" + "=" * 80)
        if trait_filter:
            print(f"🧬 TRAIT ANALYSIS REPORT - FILTERED: {trait_filter.upper()}")
        else:
            print("🧬 TRAIT ANALYSIS REPORT")
        print("=" * 80)
        
        # First, get all trait predictions
        results = TraitPredictor.predict_all(self.snps)
        
        # Define all categories
        all_categories = {
            "👁️  APPEARANCE": ["Eye Color", "Skin Pigmentation"],
            "💪 PERFORMANCE & METABOLISM": ["Muscle", "Caffeine"],
            "🥛 DIETARY SENSITIVITIES": ["Lactose", "Cilantro"],
            "🍷 LIFESTYLE & METABOLISM": ["Alcohol", "Vitamin D"],
            "👂 SENSORY": ["Bitter", "Hearing", "Tinnitus", "Connexin", "Antibiotic"],
            "😴 SLEEP & CIRCADIAN": ["Sleep", "Morning"],
            "🧠 CLINICAL RISKS": ["Alzheimer", "Diabetes", "Heart", "BRCA", "Baldness"],
            "🌍 GENEALOGY & ANCESTRY": ["Asian", "European", "African", "Indian", "American", "Neanderthal", "Mediterranean", "Jewish", "Ashkenazi", "Sephardic", "Mizrahi", "Cohen"],
            "🧪 BEHAVIORAL": ["Dopamine", "Nicotine", "Opioid", "Food"],
            "🤧 IMMUNE & ALLERGIES": [
                "Allergies", "Peanut", "Asthma", "Environmental", "Casein", "Milk", 
                "Whey", "Beta-Casein", "Beta-Lactoglobulin", "IgE", "Mast Cell",
                "Eosinophilic", "Food Allergies", "Gut Barrier", "Protein"
            ],
            "🧩 ADHD & NEURODEVELOPMENT": ["ADHD", "Autism", "Dyslexia", "Reading", "Impulsivity", "COMT", "MAOA"],
            "🦴 PHYSICAL DEVELOPMENT": ["Cleft", "Neural Tube", "Heart Defects", "Clubfoot", "Ehlers-Danlos", "Scoliosis", "Collagen", "Height", "Growth"],
            "⚧️  SEX DEVELOPMENT (DSD)": ["Androgen", "5-Alpha", "CAH", "Hypospadias", "Aromatase", "Testosterone", "Estrogen", "SHBG", "Gonadal", "Müllerian", "Swyer", "HSD", "Ovotesticular", "X-Chromosome"],
            "🧠 BRAIN STRUCTURE": [
                "Hippocampal", "Brain Atrophy", "White Matter", "Cortical", "Gray Matter", 
                "Amygdala", "Ventricle", "Prefrontal", "Corpus Callosum", "Cerebellum", 
                "Lateralization", "Language Lateralization", "Handedness"
            ],
            "🎮 BASAL GANGLIA (CAUDATE/PUTAMEN/STRIATUM)": [
                "Caudate", "Putamen", "Striatal", "Striatum", "Nucleus Accumbens", 
                "Ventral Striatum", "Globus Pallidus", "Pallidal", "Substantia Nigra", 
                "Nigrostriatal", "Basal Ganglia"
            ],
            "💀 CRANIOFACIAL ANATOMY": ["Facial Width", "Nose", "Jaw", "Shovel", "Cheekbone", "Freckles", "Iris", "Retinal"],
            "🦴 SKELETAL & BODY STRUCTURE": ["Limb Length", "Sitting Height", "Shoulder", "Muscle Bulk", "Bone Density", "Joint Flexibility", "Digit Ratio", "Hand Size"],
            "🫀 ORGAN ANATOMY": ["Heart Size", "Blood Vessel", "Liver Fat", "Visceral Fat", "Body Fat Distribution"],
            "⏳ LONGEVITY & AGING": [
                "Longevity", "Aging", "Lifespan", "Telomere", "Telomerase", "Centenarian", 
                "Healthspan", "Frailty", "Autophagy", "mTOR", "Sirtuin", "SIRT1", 
                "Mitochondrial", "Oxidative", "Antioxidant", "IGF-1", "Growth Hormone",
                "Senescent", "Cellular Cleanup", "Inflammation & Aging"
            ],
            "🩸 BLOOD TYPE": ["O Marker", "A/B Marker", "Rh Factor"]
        }
        
        # Filter categories based on trait_filter
        if trait_filter:
            trait_filter_lower = trait_filter.lower()
            filter_map = {
                'allergy': ['🤧 IMMUNE & ALLERGIES'],
                'longevity': ['⏳ LONGEVITY & AGING'],
                'brain': ['🧠 BRAIN STRUCTURE'],
                'basal': ['🎮 BASAL GANGLIA (CAUDATE/PUTAMEN/STRIATUM)'],
                'physical': ['🦴 PHYSICAL DEVELOPMENT'],
                'dsd': ['⚧️  SEX DEVELOPMENT (DSD)'],
                'adhd': ['🧩 ADHD & NEURODEVELOPMENT'],
                'genealogy': ['🌍 GENEALOGY & ANCESTRY'],
                'appearance': ['👁️  APPEARANCE'],
                'performance': ['💪 PERFORMANCE & METABOLISM'],
                'dietary': ['🥛 DIETARY SENSITIVITIES', '🍷 LIFESTYLE & METABOLISM'],
                'sleep': ['😴 SLEEP & CIRCADIAN'],
                'clinical': ['🧠 CLINICAL RISKS'],
                'behavioral': ['🧪 BEHAVIORAL'],
                'skeletal': ['🦴 SKELETAL & BODY STRUCTURE'],
                'craniofacial': ['💀 CRANIOFACIAL ANATOMY'],
                'organ': ['🫀 ORGAN ANATOMY'],
                'blood': ['🩸 BLOOD TYPE'],
                'all': list(all_categories.keys())
            }
            
            if trait_filter_lower in filter_map:
                selected_categories = {k: v for k, v in all_categories.items() 
                                    if k in filter_map[trait_filter_lower]}
            else:
                print(f"\n⚠️  Unknown trait filter: '{trait_filter}'")
                print("Use --list-traits to see available categories\n")
                return
        else:
            selected_categories = all_categories
        
        # Show blood group if included in filter
        if '🩸 BLOOD TYPE' in selected_categories or not trait_filter:
            blood_group = self.predict_blood_group(results)
            print(f"\n🩸 PREDICTED BLOOD GROUP: {blood_group}")
            
            print("\n  Blood Type Markers:")
            for trait_name, data in results.items():
                if any(keyword in trait_name for keyword in ['O Marker', 'A/B Marker', 'Rh']):
                    print(f"    • {trait_name}: {data['genotype']} at {data['rsid']} → {data['prediction']}")
            print("-" * 30)
        
        # Display selected categories
        for category, keywords in selected_categories.items():
            if category == '🩸 BLOOD TYPE':
                continue  # Already handled above
                
            category_traits = {k: v for k, v in results.items() 
                            if any(keyword in k for keyword in keywords) 
                            and not any(x in k for x in ['O Marker', 'A/B Marker', 'Rh'])}
            
            if category_traits:
                print(f"\n[{category}]")
                for trait_name, data in category_traits.items():
                    emoji = self._get_trait_emoji(trait_name)
                    print(f"  {emoji}{trait_name:<28} | {data['prediction']}")
        
        # Add haplogroup analysis if genealogy is included
        if '🌍 GENEALOGY & ANCESTRY' in selected_categories or not trait_filter:
            self.extract_haplogroups(panel_path=lineage_panel_path)
        
        # Show disclaimer (abbreviated if filtered)
        if trait_filter:
            print("\n" + "!" * 80)
            print("⚕️  IMPORTANT: This is for informational purposes only, not medical diagnosis.")
            print("Consult healthcare providers for medical decisions.")
            print("Use --trait-check (no filter) to see full disclaimer.")
            print("!" * 80 + "\n")
        else:
            self._print_comprehensive_disclaimer()        

    def _get_trait_emoji(self, trait_name: str) -> str:
        """Get emoji for a specific trait"""
        # Appearance
        if "Eye Color" in trait_name:
            return "👁️  "
        elif "Skin" in trait_name:
            return "🧬 "
        
        # Performance
        elif "Muscle" in trait_name:
            return "💪 "
        elif "Caffeine" in trait_name:
            return "☕ "
        
        # Dietary
        elif "Lactose" in trait_name:
            return "🥛 "
        elif "Alcohol" in trait_name:
            return "🍷 "
        elif "Vitamin D" in trait_name:
            return "☀️  "
        elif "Bitter" in trait_name:
            return "🥦 "
        
        # Sleep
        elif "Sleep" in trait_name or "Morning" in trait_name:
            return "😴 "
        
        # Clinical
        elif "Baldness" in trait_name:
            return "👨‍🦲 "
        elif "Alzheimer" in trait_name:
            return "🧠 "
        elif "Diabetes" in trait_name:
            return "🩺 "
        elif "Heart" in trait_name and "Defects" not in trait_name:
            return "❤️  "
        
        # Genealogy
        elif "Asian" in trait_name:
            return "🌏 "
        elif "European" in trait_name:
            return "🌍 "
        elif "African" in trait_name:
            return "🌍 "
        elif "American" in trait_name:
            return "🌎 "
        elif "Neanderthal" in trait_name:
            return "🦴 "
        
        # ADHD & Neurodevelopment
        elif "ADHD" in trait_name or "Impulsivity" in trait_name:
            return "🧩 "
        elif "Autism" in trait_name:
            return "🧩 "
        elif "Dyslexia" in trait_name or "Reading" in trait_name:
            return "📖 "
        
        # Physical Development
        elif "Cleft" in trait_name:
            return "👄 "
        elif "Neural Tube" in trait_name:
            return "🧠 "
        elif "Heart Defects" in trait_name or "Congenital Heart" in trait_name:
            return "❤️  "
        elif "Scoliosis" in trait_name:
            return "🦴 "
        elif "Height" in trait_name or "Stature" in trait_name or "Growth" in trait_name:
            return "📏 "
        elif "Collagen" in trait_name or "Ehlers-Danlos" in trait_name:
            return "🦴 "
        
        # DSD
        elif any(x in trait_name for x in ["Androgen", "CAH", "Hypospadias", "Testosterone", 
                                            "Estrogen", "Gonadal", "Swyer", "HSD", "SHBG",
                                            "Müllerian", "Ovotesticular", "X-Chromosome"]):
            return "⚧️  "
        
        # Brain anatomy
        elif "Hippocampal" in trait_name or "Hippocampus" in trait_name:
            return "🧠 "
        elif "Brain Atrophy" in trait_name or "ApoE" in trait_name:
            return "🧠 "
        elif "White Matter" in trait_name:
            return "🧠 "
        elif "Cortical" in trait_name:
            return "🧠 "
        elif "Gray Matter" in trait_name:
            return "🧠 "
        elif "Amygdala" in trait_name:
            return "🧠 "
        elif "Ventricle" in trait_name:
            return "🧠 "
        elif "Prefrontal" in trait_name:
            return "🧠 "
        elif "Corpus Callosum" in trait_name:
            return "🧠 "
        elif "Cerebellum" in trait_name:
            return "🧠 "
        elif "Lateralization" in trait_name or "Handedness" in trait_name:
            return "👋 "
        
        # Basal ganglia
        elif "Caudate" in trait_name or "Putamen" in trait_name:
            return "🎮 "
        elif "Striatal" in trait_name or "Striatum" in trait_name:
            return "🎮 "
        elif "Nucleus Accumbens" in trait_name or "Ventral Striatum" in trait_name:
            return "🎁 "
        elif "Globus Pallidus" in trait_name or "Pallidal" in trait_name:
            return "🎮 "
        elif "Substantia Nigra" in trait_name or "Nigrostriatal" in trait_name:
            return "⚫ "
        elif "Basal Ganglia" in trait_name:
            return "🎮 "
        
        # Craniofacial
        elif "Facial" in trait_name:
            return "💀 "
        elif "Nose" in trait_name:
            return "👃 "
        elif "Jaw" in trait_name:
            return "💀 "
        elif "Shovel" in trait_name or "Incisors" in trait_name:
            return "🦷 "
        elif "Cheekbone" in trait_name:
            return "💀 "
        elif "Freckles" in trait_name:
            return "☀️  "
        
        # Body structure
        elif "Limb" in trait_name or "Sitting Height" in trait_name:
            return "📏 "
        elif "Shoulder" in trait_name:
            return "💪 "
        elif "Bone Density" in trait_name:
            return "🦴 "
        elif "Joint" in trait_name or "Flexibility" in trait_name:
            return "🤸 "
        elif "Digit Ratio" in trait_name or "Hand" in trait_name:
            return "✋ "
        
        # Organs
        elif "Heart Size" in trait_name:
            return "❤️  "
        elif "Blood Vessel" in trait_name:
            return "🩸 "
        elif "Liver" in trait_name:
            return "🫀 "
        elif "Fat" in trait_name and "Distribution" in trait_name:
            return "⚖️  "
        
        # Longevity
        elif "Longevity" in trait_name or "Lifespan" in trait_name or "Centenarian" in trait_name:
            return "⏳ "
        elif "Aging" in trait_name or "Healthspan" in trait_name:
            return "🕰️  "
        elif "Telomere" in trait_name or "Telomerase" in trait_name:
            return "🧬 "
        elif "Autophagy" in trait_name or "Cellular Cleanup" in trait_name:
            return "♻️  "
        elif "mTOR" in trait_name or "Sirtuin" in trait_name or "SIRT1" in trait_name:
            return "🔬 "
        elif "Mitochondrial" in trait_name:
            return "⚡ "
        elif "Oxidative" in trait_name or "Antioxidant" in trait_name:
            return "🛡️  "
        elif "IGF-1" in trait_name or "Growth Hormone" in trait_name:
            return "📈 "
        elif "Senescent" in trait_name:
            return "🧓 "
        elif "Frailty" in trait_name:
            return "🦴 "
        
        # Food allergies
        elif "Casein" in trait_name:
            return "🥛 "
        elif "Milk" in trait_name and "Allergy" in trait_name:
            return "🥛 "
        elif "Whey" in trait_name:
            return "🥛 "
        elif "Beta-Lactoglobulin" in trait_name:
            return "🥛 "
        elif "IgE" in trait_name:
            return "🧪 "
        elif "Mast Cell" in trait_name:
            return "🔬 "
        elif "Eosinophilic" in trait_name:
            return "🔬 "
        elif "Gut Barrier" in trait_name:
            return "🛡️  "
        # Jewish ancestry
        elif "Jewish" in trait_name or "Ashkenazi" in trait_name:
            emoji = "✡️  "
        elif "Sephardic" in trait_name:
            emoji = "✡️  "
        elif "Mizrahi" in trait_name:
            emoji = "✡️  "
        elif "Cohen" in trait_name:
            emoji = "✡️  "        
        return "  "  # Default no emoji

    def _print_comprehensive_disclaimer(self):
        """Print consolidated comprehensive disclaimer covering all aspects"""
        print("\n" + "=" * 80)
        print("⚕️  COMPREHENSIVE DISCLAIMER & IMPORTANT INFORMATION")
        print("=" * 80)
        
        print("\n📋 GENERAL MEDICAL DISCLAIMER:")
        print("-" * 80)
        print("This report is for INFORMATIONAL and RESEARCH purposes ONLY.")
        print("  • This is NOT a medical diagnosis or clinical genetic test")
        print("  • SNP chip data has limitations and may contain errors")
        print("  • Having a genetic variant does NOT guarantee you will develop a condition")
        print("  • NOT having a variant does NOT guarantee you won't develop a condition")
        print("  • Many factors influence health: environment, lifestyle, epigenetics, other genes")
        print("  • Consult healthcare providers and genetic counselors for medical decisions")
        print("  • Consider professional genetic testing for health-related concerns")
        
        print("\n🩺 CLINICAL RISK MARKERS:")
        print("-" * 80)
        print("Pathogenic/Disease Risk Variants:")
        print("  • POPULATION associations, not individual certainty")
        print("  • Penetrance varies widely (some 'high risk' variants rarely cause disease)")
        print("  • Many diseases are polygenic (hundreds of genes contribute)")
        print("  • Lifestyle modifications can often overcome genetic risk")
        print("  • Regular screening is important regardless of genetic results")
        
        print("\n🩸 BLOOD TYPE:")
        print("-" * 80)
        print("  • Prediction based on ABO and Rh markers only")
        print("  • Does not include rare blood group systems (Kell, Duffy, Kidd, etc.)")
        print("  • For transfusion/medical purposes, always use professionally typed blood")
        
        print("\n🥛 CASEIN & MILK PROTEIN ALLERGIES:")
        print("-" * 80)
        print("Casein allergy ≠ Lactose intolerance:")
        print("  • Lactose intolerance: Cannot digest milk SUGAR (digestive issue)")
        print("  • Casein allergy: Immune reaction to milk PROTEIN (IgE-mediated)")
        print("  • A1 β-casein sensitivity: Inflammatory response (not true allergy)")
        print("")
        print("Types of milk reactions:")
        print("  1. IgE-mediated (immediate): Hives, swelling, anaphylaxis risk")
        print("  2. Non-IgE (delayed): Eosinophilic esophagitis, digestive issues")
        print("  3. A1 casein sensitivity: Bloating, inflammation (try A2 milk)")
        print("")
        print("Important notes:")
        print("  • Lactose-free milk still contains casein (NOT safe for protein allergy)")
        print("  • Goat/sheep milk have similar proteins (NOT safe for casein allergy)")
        print("  • True diagnosis requires: Skin prick test, IgE blood test, oral challenge")
        
        print("\n⚧️  DSD (DIFFERENCES OF SEX DEVELOPMENT):")
        print("-" * 80)
        print("DSD conditions are COMPLEX and require specialized medical evaluation:")
        print("  • SNP chips CANNOT detect chromosomal variations (Turner: 45,X; Klinefelter: 47,XXY)")
        print("  • Cannot see SRY translocations (XX male, XY female)")
        print("  • Cannot detect large deletions, structural variants, or mosaicism")
        print("  • These markers show RISK or CARRIER status, NOT diagnosis")
        print("  • Proper evaluation requires: Karyotype, hormone panels, imaging, specialist consultation")
        
        print("\n🧠 BRAIN STRUCTURE & NEUROANATOMY:")
        print("-" * 80)
        print("Anatomical variation markers:")
        print("  • Show ASSOCIATIONS with average brain structure in populations")
        print("  • Individual brain structure varies enormously (healthy range)")
        print("  • Actual volume measurements require MRI/neuroimaging")
        print("  • Brain structure ≠ brain function (neuroplasticity is powerful)")
        print("")
        print("Basal Ganglia (Caudate, Putamen, Striatum):")
        print("  • Involved in: Motor control, habits, reward, motivation")
        print("  • Associated with: Parkinson's, Huntington's, OCD, ADHD, addiction")
        print("  • Structural differences don't determine destiny")
        
        print("\n🧩 ADHD & NEURODEVELOPMENTAL:")
        print("-" * 80)
        print("  • ADHD is highly polygenic (hundreds of genes contribute)")
        print("  • Environmental factors are critical (screen time, sleep, diet, stress)")
        print("  • Diagnosis requires clinical evaluation, not genetic testing")
        print("  • Treatment is effective regardless of genetic profile")
        
        print("\n🦴 PHYSICAL DEVELOPMENT & MALFORMATIONS:")
        print("-" * 80)
        print("Birth defects and developmental conditions:")
        print("  • Most are multifactorial (genes + environment)")
        print("  • MTHFR variants: Folic acid supplementation is critical (especially pregnancy)")
        print("  • Cleft lip/palate: Can be corrected with surgery")
        print("  • Neural tube defects: Prevention with prenatal vitamins (folate/B12)")
        print("  • Prenatal screening and genetic counseling recommended for high-risk pregnancies")
        
        print("\n⏳ LONGEVITY & AGING:")
        print("-" * 80)
        print("Lifespan genetics:")
        print("  • Genetics account for ~20-30% of lifespan variation")
        print("  • Lifestyle factors account for ~70-80% (diet, exercise, sleep, stress, social)")
        print("  • FOXO3 variants: Found in centenarians but NOT required for long life")
        print("  • ApoE2: Associated with 3-5 extra years but many factors matter more")
        print("  • 'Bad' genetics can be overcome with healthy behaviors")
        print("  • 'Good' genetics don't guarantee longevity without healthy living")
        print("")
        print("The Longevity Paradox:")
        print("  • High IGF-1/GH = Taller, more muscle, BUT shorter lifespan")
        print("  • Low IGF-1/GH = Shorter stature, BUT longer lifespan (centenarian trait)")
        
        print("\n🌍 ANCESTRY & GENEALOGY:")
        print("-" * 80)
        print("  • These are ANCESTRY INFORMATIVE MARKERS, not racial classifications")
        print("  • All humans share >99.9% of DNA")
        print("  • Geographic ancestry ≠ cultural/social identity")
        print("  • Most people have mixed ancestry from multiple regions")
        print("  • Y-DNA and mtDNA analysis requires specific haplogroup testing")
        
        print("\n⚠️  LIMITATIONS OF SNP CHIP DATA:")
        print("-" * 80)
        print("What SNP chips CAN'T detect:")
        print("  • Chromosome number abnormalities (aneuploidy)")
        print("  • Large deletions or duplications (CNVs)")
        print("  • Structural rearrangements (translocations, inversions)")
        print("  • Trinucleotide repeat expansions (Huntington's, Fragile X)")
        print("  • Most rare variants (only common SNPs are tested)")
        print("  • Mosaicism (different cells with different DNA)")
        print("  • Mitochondrial DNA mutations (limited coverage)")
        print("  • Epigenetic modifications (DNA methylation)")
        
        print("\n✅ NEXT STEPS & RESOURCES:")
        print("-" * 80)
        print("If you have health concerns based on these results:")
        print("  1. Consult your primary care physician")
        print("  2. Request referral to genetic counselor for interpretation")
        print("  3. Consider clinical genetic testing (more comprehensive than consumer tests)")
        print("  4. Don't make major medical decisions based on this report alone")
        print("")
        print("Resources:")
        print("  • National Society of Genetic Counselors: www.nsgc.org")
        print("  • Find a Genetic Counselor: www.findageneticcounselor.com")
        print("  • ClinVar Database: www.ncbi.nlm.nih.gov/clinvar")
        print("  • OMIM (genetic disorders): www.omim.org")
        print("  • GeneReviews: www.ncbi.nlm.nih.gov/books/NBK1116")
        
        print("\n💡 REMEMBER:")
        print("-" * 80)
        print("  • Genetics load the gun, but environment pulls the trigger")
        print("  • You are NOT your genes - epigenetics and lifestyle matter enormously")
        print("  • This tool is for education and curiosity, not medical diagnosis")
        print("  • When in doubt, consult qualified healthcare professionals")

        print("\n✡️  JEWISH ANCESTRY & GENETIC DISEASES:")
        print("-" * 80)
        print("Jewish Ancestry Markers:")
        print("  • Ashkenazi Jews: Central/Eastern European Jewish populations")
        print("  • Sephardic Jews: Iberian/Mediterranean Jewish populations")
        print("  • Mizrahi Jews: Middle Eastern/North African Jewish populations")
        print("  • Cohen Modal Haplotype: Y-DNA marker for Jewish priestly lineage")
        print("")
        print("Ashkenazi Founder Effects:")
        print("  • Due to population bottlenecks, certain genetic diseases are more common")
        print("  • Carrier frequency: 1 in 4 Ashkenazi Jews carries at least one disease allele")
        print("  • Being a carrier means you have ONE copy (not affected, but can pass to children)")
        print("  • Both parents must be carriers for a child to be affected (25% chance)")
        print("")
        print("Common Ashkenazi Genetic Diseases:")
        print("  • Tay-Sachs: Fatal neurodegenerative disease (1 in 30 carriers)")
        print("  • Gaucher: Enzyme deficiency (1 in 15 carriers)")
        print("  • Canavan: White matter disease (1 in 40 carriers)")
        print("  • Familial Dysautonomia: Nervous system disorder (1 in 30 carriers)")
        print("  • BRCA1/BRCA2 Founders: Breast/ovarian cancer risk (1 in 40 carriers)")
        print("")
        print("CRITICAL FOR FAMILY PLANNING:")
        print("  • If both partners are Ashkenazi Jewish, carrier screening is ESSENTIAL")
        print("  • Genetic counseling recommended before pregnancy")
        print("  • Prenatal testing available if both parents are carriers")
        print("  • These SNP chips may NOT test all known mutations")
        print("  • Comprehensive Jewish genetic panel testing recommended for certainty")
        
        print("\n" + "=" * 80 + "\n")
    
    @staticmethod
    def list_available_traits():
        """List all available trait categories for filtering"""
        print("\n" + "=" * 80)
        print("AVAILABLE TRAIT CATEGORIES")
        print("=" * 80)
        print("\nUse with: --trait <category_name>")
        print("Example: python3 dna_snp_analyzer.py file.txt --trait allergy\n")
        
        categories = {
            "allergy": "🤧 Food & Environmental Allergies (casein, peanut, milk, etc.)",
            "longevity": "⏳ Longevity & Aging markers",
            "brain": "🧠 Brain Structure (hippocampus, cortex, white matter, etc.)",
            "basal": "🎮 Basal Ganglia (caudate, putamen, striatum)",
            "physical": "🦴 Physical Development (birth defects, malformations)",
            "dsd": "⚧️  Sex Development (DSD conditions)",
            "adhd": "🧩 ADHD & Neurodevelopmental",
            "genealogy": "🌍 Ancestry & Genealogy",
            "appearance": "👁️  Physical Appearance (eyes, skin, hair)",
            "performance": "💪 Athletic Performance & Metabolism",
            "dietary": "🥛 Dietary Sensitivities (lactose, caffeine, alcohol)",
            "sleep": "😴 Sleep & Circadian Rhythm",
            "clinical": "🧠 Clinical Disease Risks",
            "behavioral": "🧪 Behavioral Traits (addiction, dopamine)",
            "skeletal": "🦴 Skeletal & Body Structure",
            "craniofacial": "💀 Skull & Facial Anatomy",
            "organ": "🫀 Organ Anatomy",
            "blood": "🩸 Blood Type"
        }
        
        for key, description in sorted(categories.items()):
            print(f"  {key:<15} - {description}")
        
        print("\n" + "=" * 80)
        print("TIP: Use 'all' to show all traits (same as --trait-check)")
        print("=" * 80 + "\n")
    """Analyze DNA data against variant databases"""
    
    def analyze(self, rsid_list: Optional[List[str]] = None, max_snps: int = 100):
        """Analyze SNPs against variant databases"""
        self.results = []
        
        if rsid_list:
            snps_to_analyze = [snp for snp in self.snps if snp.rsid in rsid_list]
        else:
            snps_to_analyze = self.snps[:max_snps]
        
        print(f"Analyzing {len(snps_to_analyze)} SNPs...")
        print("(This may take a while for online queries)\n")
        
        found_count = 0
        for i, snp in enumerate(snps_to_analyze, 1):
            if i % 10 == 0:
                print(f"Progress: {i}/{len(snps_to_analyze)} - Found info for {found_count} SNPs")
            
            # Pass chromosome and position for position-based lookups
            variant_info = self.db.query(snp.rsid, chromosome=snp.chromosome, position=snp.position)
            if variant_info:
                self.results.append((snp, variant_info))
                found_count += 1
        
        print(f"\nAnalysis complete!")
        print(f"Found information for {len(self.results)} out of {len(snps_to_analyze)} SNPs")
        
        if len(self.db.failed_queries) > 0:
            print(f"Note: {len(self.db.failed_queries)} queries failed or returned no data\n")
    def compare_relationships(self, snps1, snps2):
        # If either list is None or empty, return None to avoid the Iterator error
        if not snps1 or not snps2:
            return None
            
        p2_map = {s.rsid: s.genotype for s in snps2 if s.genotype and s.genotype != '--'}
        
        shared_count = 0
        half_match = 0
        
        for s1 in snps1:
            if s1.rsid in p2_map:
                shared_count += 1
                # Using set intersection to find shared alleles
                if set(s1.genotype) & set(p2_map[s1.rsid]):
                    half_match += 1
        
        if shared_count == 0: return None
    
        if shared_count == 0:
            return {"shared_markers": 0, "match_pct": 0.0, "prediction": "No overlapping markers found"}
        
        match_pct = (half_match / shared_count) * 100
        
        if match_pct >= 98:   pred = "Identical twin / Self"
        elif match_pct >= 45: pred = "Parent–child or full sibling"
        elif match_pct >= 25: pred = "Half-sibling / grandparent–grandchild / aunt–niece"
        elif match_pct >= 12: pred = "First cousin"
        elif match_pct >=  3: pred = "Second cousin or more distant"
        else:                 pred = "Unrelated"    
        return {"shared_markers": shared_count, "match_pct": match_pct, "prediction": pred}
    def generate_report(self, output_file: Optional[str] = None):
        """Generate comprehensive analysis report"""
        
        # Categorize results by clinical significance
        pathogenic = []
        likely_pathogenic = []
        benign = []
        likely_benign = []
        uncertain = []
        other = []
        
        for snp, info in self.results:
            trait_lower = info.trait.lower()
            if 'pathogenic' in trait_lower and 'likely' not in trait_lower and 'benign' not in trait_lower:
                pathogenic.append((snp, info))
            elif 'likely pathogenic' in trait_lower or 'likely_pathogenic' in trait_lower:
                likely_pathogenic.append((snp, info))
            elif 'benign' in trait_lower and 'likely' not in trait_lower:
                benign.append((snp, info))
            elif 'likely benign' in trait_lower or 'likely_benign' in trait_lower:
                likely_benign.append((snp, info))
            elif 'uncertain' in trait_lower or 'unknown' in trait_lower or 'conflicting' in trait_lower:
                uncertain.append((snp, info))
            else:
                other.append((snp, info))

        lineage = self.extract_lineage_markers()
        y_total = len(lineage['y_markers'])
        y_callable = len(lineage['y_callable'])
        mt_total = len(lineage['mt_markers'])
        mt_callable = len(lineage['mt_callable'])
        inference = self.infer_haplogroups_best_effort()

        y_top = inference['y_candidates'][0] if inference['y_candidates'] else None
        mt_top = inference['mt_candidates'][0] if inference['mt_candidates'] else None
        y_summary = (
            f"{y_top['name']} ({y_top['confidence']}, score={y_top['score']:.2f})"
            if y_top else "No supported candidate"
        )
        mt_summary = (
            f"{mt_top['name']} ({mt_top['confidence']}, score={mt_top['score']:.2f})"
            if mt_top else "No supported candidate"
        )
        
        report_lines = [
            "=" * 80,
            "DNA SNP ANALYSIS REPORT",
            "=" * 80,
            f"\nGenerated: {self._get_timestamp()}",
            f"File Format: {self.detected_format.format.value if self.detected_format else 'Unknown'}",
            f"Detection Confidence: {self.detected_format.confidence * 100:.1f}%" if self.detected_format else "",
            f"\nTotal SNPs loaded: {len(self.snps):,}",
            f"SNPs analyzed: {min(len(self.snps), len(self.results) * 2):,}",
            f"SNPs with variant information: {len(self.results)}\n",
            f"Y-DNA markers (callable/total): {y_callable}/{y_total}",
            f"mtDNA markers (callable/total): {mt_callable}/{mt_total}",
            f"Best-effort Y candidate: {y_summary}",
            f"Best-effort mt candidate: {mt_summary}\n",
            "=" * 80,
        ]
        
#        # Add inside generate_report method
#        traits = self.predict_traits()
#        report_lines.extend([
#            "\n🧬 PREDICTED PHYSICAL TRAITS",
#            "=" * 80,
#            f"👁️  Eye Color Prediction: {traits['prediction']}",
#            "   Markers Checked:"
#        ])
#        for m in traits['markers_found']:
#            report_lines.append(f"   - {m['rsid']} ({m['gene']}): {m['genotype']} -> {m['note']}
#            
        # Add summary section
        report_lines.extend([
            "\n📊 CLINICAL SIGNIFICANCE SUMMARY",
            "=" * 80,
            f"⚠️  Pathogenic variants: {len(pathogenic)}",
            f"⚠️  Likely pathogenic variants: {len(likely_pathogenic)}",
            f"❓ Uncertain significance: {len(uncertain)}",
            f"✓  Benign variants: {len(benign)}",
            f"✓  Likely benign variants: {len(likely_benign)}",
            f"ℹ️  Other/Informational: {len(other)}",
            ""
        ])
        
        # Add important disclaimer
        report_lines.extend([
            "=" * 80,
            "⚕️  IMPORTANT MEDICAL DISCLAIMER",
            "=" * 80,
            "This report is for INFORMATIONAL and RESEARCH purposes only.",
            "• This is NOT a medical diagnosis",
            "• Having a pathogenic variant does not mean you will develop a condition",
            "• Many factors influence health outcomes (environment, lifestyle, other genes)",
            "• Consult a genetic counselor or healthcare provider for medical advice",
            "• Consider professional genetic testing and counseling for health decisions",
            "=" * 80,
            "\n"
        ])
        
        # Section: Pathogenic and Likely Pathogenic (most important)
        if pathogenic or likely_pathogenic:
            report_lines.extend([
                "🔴 PATHOGENIC AND LIKELY PATHOGENIC VARIANTS",
                "=" * 80,
                "These variants are associated with disease or increased disease risk.",
                "⚠️  IMPORTANT: Consult with a healthcare provider or genetic counselor.\n"
            ])
            
            for snp, info in pathogenic + likely_pathogenic:
                report_lines.extend(self._format_variant_detail(snp, info, detailed=True))
        
        # Section: Uncertain Significance
        if uncertain:
            report_lines.extend([
                "\n❓ VARIANTS OF UNCERTAIN SIGNIFICANCE (VUS)",
                "=" * 80,
                "These variants have unclear clinical implications.",
                "More research is needed to understand their effects.\n"
            ])
            
            for snp, info in uncertain:
                report_lines.extend(self._format_variant_detail(snp, info, detailed=False))
        
        # Section: Benign variants (collapsed)
        if benign or likely_benign:
            report_lines.extend([
                f"\n✓ BENIGN AND LIKELY BENIGN VARIANTS ({len(benign) + len(likely_benign)} total)",
                "=" * 80,
                "These variants are not expected to cause disease.",
                "(Showing first 5 only)\n"
            ])
            
            for snp, info in (benign + likely_benign)[:5]:
                report_lines.extend(self._format_variant_detail(snp, info, detailed=False))
            
            if len(benign) + len(likely_benign) > 5:
                report_lines.append(f"... and {len(benign) + len(likely_benign) - 5} more benign variants\n")
        
        # Section: Other variants
        if other:
            report_lines.extend([
                f"\nℹ️  OTHER VARIANTS ({len(other)} total)",
                "=" * 80,
                "These variants have informational or research value.",
                "(Showing first 10 only)\n"
            ])
            
            for snp, info in other[:10]:
                report_lines.extend(self._format_variant_detail(snp, info, detailed=False))
            
            if len(other) > 10:
                report_lines.append(f"... and {len(other) - 10} more variants\n")
        
        # Add interpretation guide
        report_lines.extend([
            "\n" + "=" * 80,
            "📖 UNDERSTANDING YOUR RESULTS",
            "=" * 80,
            "",
            "CLINICAL SIGNIFICANCE EXPLAINED:",
            "",
            "• Pathogenic: Strong evidence this variant causes disease",
            "• Likely Pathogenic: Probable disease-causing, but not definitive",
            "• Uncertain Significance (VUS): Insufficient evidence to classify",
            "• Likely Benign: Probably not disease-causing",
            "• Benign: Not disease-causing",
            "",
            "YOUR GENOTYPE:",
            "• Two letters (e.g., AA, AG, GG) represent your two DNA copies",
            "• One copy from each parent",
            "• Different combinations may have different effects",
            "",
            "NEXT STEPS:",
            "1. Review pathogenic/likely pathogenic variants with a healthcare provider",
            "2. Consider genetic counseling for personalized interpretation",
            "3. DO NOT make medical decisions based on this report alone",
            "4. Professional genetic testing may provide more accurate results",
            "",
            "RESOURCES:",
            "• National Society of Genetic Counselors: www.nsgc.org",
            "• Find a Genetic Counselor: www.findageneticcounselor.com",
            "• ClinVar Database: www.ncbi.nlm.nih.gov/clinvar",
            "",
            "=" * 80
        ])
        
        report = "\n".join(report_lines)
        
        if output_file:
            with open(output_file, 'w') as f:
                f.write(report)
            print(f"\n✅ Report saved to {output_file}")
            print(f"📄 Found {len(pathogenic) + len(likely_pathogenic)} variants requiring attention")
        else:
            print(report)
        
        return report
    
    def _format_variant_detail(self, snp: SNP, info: VariantInfo, detailed: bool = False) -> List[str]:
        """Format a single variant for the report"""
        lines = [f"\n{'-' * 80}"]
        
        # Header with SNP ID and gene
        header = f"🧬 {snp.rsid}"
        if info.gene:
            header += f" (Gene: {info.gene})"
        lines.append(header)
        
        # Location and genotype
        lines.extend([
            f"📍 Location: Chromosome {snp.chromosome}, Position {snp.position:,}",
            f"🧬 Your Genotype: {snp.genotype}",
        ])
        
        # Clinical significance
        significance_emoji = "⚠️" if "pathogenic" in info.trait.lower() else "ℹ️"
        lines.append(f"{significance_emoji} Clinical Significance: {info.trait}")
        
        # Risk allele if available
        if info.risk_allele:
            lines.append(f"⚠️  Risk Allele: {info.risk_allele}")
        
        # Associated condition/trait
        if info.summary and info.summary != info.trait:
            summary_text = info.summary[:300] + "..." if len(info.summary) > 300 else info.summary
            lines.append(f"📋 Associated Condition: {summary_text}")
        
        # What this means (for detailed view)
        if detailed:
            lines.extend([
                "",
                "💡 WHAT THIS MEANS:",
                self._get_variant_interpretation(snp, info)
            ])
        
        # Source and reference
        lines.extend([
            f"📚 Source: {info.source}",
            f"🔗 Reference: {info.reference_url}",
        ])
        
        return lines
    
    def _get_variant_interpretation(self, snp: SNP, info: VariantInfo) -> str:
        """Get interpretation text for a variant"""
        trait_lower = info.trait.lower()
        
        if 'pathogenic' in trait_lower and 'likely' not in trait_lower and 'benign' not in trait_lower:
            return ("   This variant is classified as disease-causing. However, having this\n"
                   "   variant does not guarantee you will develop the associated condition.\n"
                   "   Many factors influence disease development. Discuss with your doctor.")
        elif 'likely pathogenic' in trait_lower:
            return ("   This variant is probably disease-causing, but evidence is not conclusive.\n"
                   "   Consider genetic counseling to understand your personal risk.")
        elif 'uncertain' in trait_lower or 'unknown' in trait_lower:
            return ("   Current research is insufficient to determine if this variant affects health.\n"
                   "   Its significance may be reclassified as more data becomes available.")
        elif 'benign' in trait_lower:
            return ("   This variant is not expected to cause disease or increase health risks.\n"
                   "   It represents normal human genetic variation.")
        else:
            return ("   This variant has been documented but may not have direct health implications.\n"
                   "   It may be useful for ancestry or trait information.")
    
    def _get_timestamp(self) -> str:
        """Get current timestamp for report"""
        from datetime import datetime
        return datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    
    def close(self):
        """Clean up resources"""
        if hasattr(self, 'db') and self.db:
            self.db.close()

#class DNAComparator:
#    """Compares two DNA files to determine biological relationship"""
#    
#    RELATIONSHIPS = {
#        (3300, 3700): "Identical Twin / Self",
#        (3300, 3500): "Parent / Child",
#        (2200, 3300): "Full Sibling",
#        (1300, 2200): "Grandparent / Grandchild / Half-Sibling / Aunt / Uncle",
#        (600, 1300): "First Cousin",
#        (200, 600): "Second Cousin",
#    }
#
#    def compare(self, snps1: List[SNP], snps2: List[SNP]):
#        # 1. Create a map for faster lookup
#        map2 = {s.rsid: s.genotype for s in snps2}
#        
#        matches = 0
#        total_common = 0
#        
#        for s1 in snps1:
#            if s1.rsid in map2:
#                total_common += 1
#                genotype1 = set(s1.genotype)
#                genotype2 = set(map2[s1.rsid])
#                
#                # Check for shared alleles (Half-match)
#                if genotype1 & genotype2:
#                    matches += 1
#        
#        # Calculate shared percentage (highly simplified)
#        shared_pct = (matches / total_common) * 100 if total_common > 0 else 0
#        return shared_pct
#
#    def predict_relationship(self, shared_pct):
#        # In a real scenario, this would use Centimorgans (cM)
#        # 50% shared DNA is typically Parent/Child or Sibling
#        if shared_pct > 95: return "Parent/Child or Identical Twin"
#        if shared_pct > 70: return "Full Sibling"
#        if shared_pct > 40: return "Grandparent/Grandchild or Half-Sibling"
#        return "Unrelated or Distant"

def print_usage_guide():
    """Print comprehensive usage guide"""
    guide = """
╔══════════════════════════════════════════════════════════════════════════════╗
║                        DNA SNP ANALYZER - USAGE GUIDE                        ║
╚══════════════════════════════════════════════════════════════════════════════╝

DESCRIPTION:
  Analyze DNA SNP data with automatic format detection. Supports multiple
  DNA testing formats and queries online/offline variant databases.

SUPPORTED FORMATS:
  • 23andMe raw data files
  • AncestryDNA raw data files
  • MyHeritage DNA files
  • FamilyTreeDNA files
  • VCF (Variant Call Format) files
  • Gzip-compressed versions of any above (.gz)

BASIC USAGE:
  python3 dna_snp_analyzer.py <dna_file> [options]

COMMON EXAMPLES:

  1. Basic analysis (auto-detects format, analyzes first 100 SNPs):
     python3 dna_snp_analyzer.py my_dna_data.txt

  2. Identify file format only (no analysis):
     python3 dna_snp_analyzer.py my_file.txt --identify-only

  3. Analyze more SNPs:
     python3 dna_snp_analyzer.py genome.txt --max-snps 500

  4. Analyze specific SNPs of interest:
     python3 dna_snp_analyzer.py data.txt --rsids rs1234567 rs7654321 rs9999999

  5. Save report to file:
     python3 dna_snp_analyzer.py data.txt -o my_report.txt

  6. Use local database cache (faster, works offline):
     python3 dna_snp_analyzer.py data.txt --db variants.db

  7. Offline mode (requires pre-populated local database):
     python3 dna_snp_analyzer.py data.txt --db variants.db --offline

  8. If you get SSL certificate errors:
     python3 dna_snp_analyzer.py data.txt --no-ssl-verify

  9. Comprehensive analysis with caching:
     python3 dna_snp_analyzer.py genome.vcf.gz --db variants.db --max-snps 1000 -o report.txt
     
  10. Compare two files for family relationship
     python3 dna_snp_analyzer.py user_a.txt --compare user_b.txt

  11. Show specific trait category:
     python3 dna_snp_analyzer.py data.txt --trait allergy
     
  12. Analyze multiple files for specific trait:
     python3 dna_snp_analyzer.py *.txt --trait longevity
     python3 dna_snp_analyzer.py person1.txt person2.txt person3.txt --trait brain
     
  13. List available trait categories:
     python3 dna_snp_analyzer.py --list-traits

  14. Run best-effort Y/mt haplogroup inference:
     python3 dna_snp_analyzer.py data.txt --lineage-infer

  15. Use custom haplogroup marker panel:
     python3 dna_snp_analyzer.py data.txt --lineage-infer --lineage-panel lineage_panel.json

OPTIONS:
  dna_file              Path to your DNA data file (required)
  
  --identify-only       Only identify the file format, don't analyze
  
  --db PATH             Path to local SQLite database for caching results
                        (creates new database if it doesn't exist)
  
  --offline             Use only local database (no internet queries)
                        Requires --db with pre-populated database
  
  --no-ssl-verify       Disable SSL certificate verification for OpenSNP
                        Use this if you get SSL certificate errors
  
  --rsids RS1 RS2 ...   Analyze only specific RSIDs (e.g., rs1234567)
                        Default: analyzes first --max-snps SNPs
  
  --max-snps N          Maximum number of SNPs to analyze
                        Default: 100
  
  -o, --output FILE     Save report to specified file
                        Default: prints to console

  --lineage-infer       Run best-effort Y-DNA and mtDNA haplogroup inference
                        with confidence scoring (high/medium/low)

  --lineage-panel PATH  Optional JSON panel file with custom Y/mt marker rules
                        (overrides built-in starter panel)

  --trait-check         Fast mode. Runs only physical trait predictions.
                            - 🩸 Blood: ABO Group and Rh (+/-) Factor.
                            - 👂 Sensory: Tinnitus and Hearing Loss markers.
                            - 🤧 Immune: Environmental and Peanut allergy risks.
                            - 🧠 Behavioral: Dopamine reward and Addiction markers.
                            - 👁️ Eye Color (Blue/Brown/Hazel)
                            - 💪 Muscle Performance (Power vs. Endurance)
                            - ☕ Caffeine Sensitivity (Fast/Slow Metabolizer)
                            - 🥛 Lactose Intolerance
                            - 🍷 Alcohol Flush (ALDH2)
                            - ☀️ Vitamin D Transport (GC)
                            - 🥦 Bitter Taste (TAS2R38)
                            - ⏰ Morning/Night Person (CLOCK)
                            - 😴 Sleep Duration (DEC2)
                            - 🧬 Skin Pigmentation (SLC24A5)
                            - 👨‍🦲 Male Pattern Baldness (AR)
                            - 🧠 Alzheimer's Risk (APOE)
                            - 🍬 Type 2 Diabetes (TCF7L2)
                            - 🫀 Coronary Artery Disease (9p21)
                            - 🌏 East Asian & Native American (EDAR)
                            - 🌍 Sub-Saharan African (DARC)
                            - 🇪🇺 Northern/Central European (HERC2/MCM6)
                            - 🧬 Haplogroup potential indicators
                            - 📜 Genealogy:
                                - 🌎 Continental Signals (Africa, Asia, Europe, Americas)
                                - Deep Ancestry (Neanderthal Variants)
                                - Migration Markers (Ancient South Asian, Middle Eastern)
                                - 🦴 Archaic: Neanderthal DNA variants.
                                - 🗺️ Lineage: Y-DNA and mtDNA detection.

DATA SOURCES:
  • Primary: MyVariant.info (aggregates ClinVar, dbSNP, and other databases)
  • Secondary: OpenSNP (https://opensnp.org) - open genetic database
  • All results include reference URLs for verification
  • Local caching available for offline use

TIPS:
  • Start with --max-snps 50 to test without rate limiting
  • Use --db to cache results and speed up future analyses
  • Compressed files (.gz) are supported automatically
  • Use --identify-only first if unsure about file format
  • For comprehensive analysis, increase --max-snps gradually

WORKFLOW:
  1. Script auto-detects your file format
  2. Shows detection confidence and preview
  3. Asks confirmation if confidence is low
  4. Loads and parses SNP data
  5. Queries variant databases (online or local)
  6. Generates detailed report with references

GETTING HELP:
  python3 dna_analyzer.py --help     Show this guide
  python3 dna_analyzer.py            Show this guide (no arguments)

REQUIREMENTS:
  • Python 3.6+
  • requests library (install: pip install requests)
  • Internet connection (unless using --offline mode)

╚══════════════════════════════════════════════════════════════════════════════╝
"""
    print(guide)

def main():
    """Main entry point for CLI usage"""
    import argparse
    import sys
    import glob
    
    # Debug: check what methods DNAAnalyzer has
    print("DNAAnalyzer methods:", [m for m in dir(DNAAnalyzer) if not m.startswith('_')])
    
    # If no arguments provided, show usage guide
    if len(sys.argv) == 1:
        print_usage_guide()
        sys.exit(0)
    
    parser = argparse.ArgumentParser(
        description='DNA SNP Analyzer - Analyze genetic data with automatic format detection',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='Run without arguments to see the full usage guide',
        add_help=True
    )
    parser.add_argument('dna_file', nargs='+', help='Path to DNA data file(s) - supports wildcards like *.txt')
    parser.add_argument('--db', help='Path to local SQLite database (optional)')
    parser.add_argument('--offline', action='store_true', help='Use only local database')
    parser.add_argument('--no-ssl-verify', action='store_true', help='Disable SSL certificate verification (use if getting SSL errors)')
    parser.add_argument('--rsids', nargs='+', help='Specific RSIDs to analyze')
    parser.add_argument('--max-snps', type=int, default=100, help='Maximum SNPs to analyze (default: 100)')
    parser.add_argument('--output', '-o', help='Output report file')
    parser.add_argument('--identify-only', action='store_true', help='Only identify file format, do not analyze')
    parser.add_argument('--guide', action='store_true', help='Show detailed usage guide')
    parser.add_argument('--trait-check', action='store_true', help='Fast mode. Run ONLY physical trait predictions (all traits)')
    parser.add_argument('--trait', type=str, help='Show only specific trait category (e.g., allergy, longevity, brain, physical)')
    parser.add_argument('--compare', type=str, help='Path to a second DNA file to compare for relationship')
    parser.add_argument('--list-traits', action='store_true', help='List all available trait categories')
    parser.add_argument('--lineage-infer', action='store_true', help='Run best-effort Y/mt haplogroup inference with confidence scores')
    parser.add_argument('--lineage-panel', type=str, help='Optional JSON panel for custom Y/mt haplogroup marker rules')
    
    args = parser.parse_args()
    
    # Show guide if requested
    if args.guide:
        print_usage_guide()
        sys.exit(0)
    
    # List available traits
    if args.list_traits:
        DNAAnalyzer.list_available_traits()
        sys.exit(0)
    
    # Validate arguments
    if not args.dna_file:
        print("ERROR: DNA file path is required\n")
        print_usage_guide()
        sys.exit(1)
    
    # Handle wildcards - expand file patterns
    file_list = []
    for pattern in args.dna_file:
        matched_files = glob.glob(pattern)
        if matched_files:
            file_list.extend(matched_files)
        else:
            # If no match, treat as literal filename
            file_list.append(pattern)
    
    if not file_list:
        print("ERROR: No files found matching the pattern")
        sys.exit(1)
    
    # Identify only mode
    if args.identify_only:
        identifier = DNAFileIdentifier()
        for filepath in file_list:
            result = identifier.identify(filepath)
            print(f"\n{'='*60}")
            print(f"File: {filepath}")
            print(f"Format: {result.format.value}")
            print(f"Confidence: {result.confidence * 100:.1f}%")
            print(f"\nSample lines:")
            for i, line in enumerate(result.sample_lines, 1):
                print(f"  {i}: {line[:80]}")
            print(f"\nRecommendations:")
            for rec in result.recommendations:
                print(f"  - {rec}")
            print(f"{'='*60}")
        return
    
    # Multiple file trait analysis mode
    if args.trait or args.trait_check:
        for i, filepath in enumerate(file_list):
            if i > 0:
                print("\n" + "="*80)
                print("="*80 + "\n")
            
            print(f"Processing file {i+1}/{len(file_list)}: {filepath}")
            
            analyzer = DNAAnalyzer(
                db_path=args.db,
                use_online=not args.offline,
                verify_ssl=not args.no_ssl_verify
            )
            
            try:
                analyzer.load_dna_file(filepath)
                
                if args.trait:
                    # Filter specific trait
                    analyzer.run_trait_check(
                        trait_filter=args.trait,
                        lineage_panel_path=args.lineage_panel
                    )
                else:
                    # Show all traits
                    analyzer.run_trait_check(lineage_panel_path=args.lineage_panel)

                if args.lineage_infer and args.trait and args.trait.lower() != 'genealogy':
                    analyzer.print_haplogroup_inference(panel_path=args.lineage_panel)
                    
            except KeyboardInterrupt:
                print(f"\n\nAnalysis interrupted by user on file: {filepath}")
                if hasattr(analyzer, 'db') and analyzer.db:
                    analyzer.db.close()
                sys.exit(1)
            except Exception as e:
                print(f"Error processing {filepath}: {e}")
                import traceback
                traceback.print_exc()
            finally:
                # Safe cleanup
                if hasattr(analyzer, 'db') and analyzer.db:
                    analyzer.db.close()
        
        return    
    # Single file mode (original behavior)
    if len(file_list) > 1:
        print("ERROR: Multiple files only supported with --trait or --trait-check")
        print("For standard analysis, please specify a single file")
        sys.exit(1)
    
    filepath = file_list[0]
    
    # Full analysis mode
    analyzer = DNAAnalyzer(
        db_path=args.db,
        use_online=not args.offline,
        verify_ssl=not args.no_ssl_verify
    )

    if args.compare:
        print(f"\n[ COMPARISON MODE ]")
        analyzer.load_dna_file(filepath)
        snps1 = analyzer.snps 
        
        if not snps1:
            print(f"ERROR: Person 1 file ({filepath}) resulted in 0 SNPs.")
            return

        print(f"Loading Person 2: {args.compare}...")
        
        id_result = DNAFileIdentifier().identify(args.compare)
        parser = DNAParser()
        
        if id_result.format == FileFormat.ANCESTRY_DNA:
            snps2 = parser.parse_ancestry(args.compare)
        elif id_result.format == FileFormat.MY_HERITAGE:
            snps2 = parser.parse_myheritage(args.compare)
        else:
            snps2 = parser.parse_23andme(args.compare)

        if not snps2:
            print(f"ERROR: Could not parse Person 2 ({args.compare}).")
            return

        print(f"Comparing {len(snps1):,} markers vs {len(snps2):,} markers...")
        
        results = analyzer.compare_relationships(snps1, snps2)
        
        if results:
            print(f"\n{'='*45}")
            print(f"        RELATIONSHIP PREDICTION")
            print(f"{'='*45}")
            print(f" Overlapping SNPs:  {results['shared_markers']:,}")
            print(f" Genetic Match:     {results['match_pct']:.2f}%")
            print(f" Likely Relation:   {results['prediction']}")
            print(f"{'='*45}\n")
        return            
        
    try:
        analyzer.load_dna_file(filepath)
        analyzer.analyze(rsid_list=args.rsids, max_snps=args.max_snps)
        if args.lineage_infer:
            analyzer.extract_haplogroups(panel_path=args.lineage_panel)
        analyzer.generate_report(output_file=args.output)
    except KeyboardInterrupt:
        print("\n\nAnalysis interrupted by user")
        analyzer.close()
        sys.exit(1)
    except Exception as e:
        print(f"\nError during analysis: {e}")
        analyzer.close()
        sys.exit(1)
    finally:
        analyzer.close()

if __name__ == '__main__':
    main()
