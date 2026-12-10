use bio::io::gff;
use coitrees::{COITree, IntervalNode};
use std::collections::HashMap;
use std::error::Error;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::time::Instant;

extern crate bio_types;
extern crate fnv;

use bio_types::strand::Strand;
use fnv::FnvHashMap;

use indicatif::ProgressBar;
use linecount::count_lines;

struct ExonRecord {
    seqname: String,
    start: i32,
    end: i32,
    strand: Strand,
    exon_number: Option<i32>,
}

pub fn read(ann_file_adr: &String) -> Result<gff::Reader<File>, Box<dyn Error>> {
    let ann_file_adr_split: Vec<&str> = ann_file_adr.split('.').collect();
    let file_type: &str = ann_file_adr_split.last().copied().unwrap_or("default string");
    log::info!("reading the {} file and building the tree.", file_type);
    let ann_type: gff::GffType = if file_type == "gtf" {
        gff::GffType::GTF2
    } else if file_type == "gff3" || file_type == "gff" {
        gff::GffType::GFF3
    } else {
        gff::GffType::GFF2
    };

    Ok(gff::Reader::from_file(ann_file_adr, ann_type).expect("Error in reading annotation file."))
}

pub struct ExonNode {
    pub start: i32,
    pub end: i32,
    pub tid: i32,
    pub tpos_start: i32,
    pub strand: Strand,
}

impl std::fmt::Display for ExonNode {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(
            f,
            "(start: {}, end : {}, tid : {}, tpos: {}, strand: {})",
            self.start, self.end, self.tid, self.tpos_start, self.strand
        )
    }
}

impl Clone for ExonNode {
    fn clone(&self) -> Self {
        let new_exon: ExonNode = ExonNode {
            start: self.start,
            end: self.end,
            tid: self.tid,
            tpos_start: self.tpos_start,
            strand: self.strand,
        };
        new_exon
    }
}

pub fn load_tree(
    index_dir: &String,
    transcripts_map: &mut HashMap<String, i32>,
    transcripts: &mut Vec<String>,
    txp_lengths: &mut Vec<i32>,
) -> Result<FnvHashMap<String, COITree<ExonNode, u32>>, Box<dyn Error>> {
    log::info!("Loading parsed GTF...");
    let index_dir_path = Path::new(index_dir);
    // load info
    let mut file_path = index_dir_path.join("gtf.map");
    let mut ifile = File::open(file_path.to_str().unwrap()).expect("Could not open index file!");
    let mut ireader = BufReader::new(ifile);
    for line in ireader.lines() {
        let line_str = line.unwrap();
        let cols: Vec<&str> = line_str.trim().split('\t').collect();
        transcripts_map.insert(cols[0].to_string(), cols[1].parse::<i32>().unwrap());
    }
    file_path = index_dir_path.join("gtf.name");
    ifile = File::open(file_path.to_str().unwrap()).expect("Could not open index file!");
    ireader = BufReader::new(ifile);
    for line in ireader.lines() {
        transcripts.push(line.unwrap().trim().to_string());
    }
    file_path = index_dir_path.join("gtf.len");
    ifile = File::open(file_path.to_str().unwrap()).expect("Could not open index file!");
    ireader = BufReader::new(ifile);
    for line in ireader.lines() {
        txp_lengths.push(line.unwrap().parse::<i32>().unwrap());
    }
    //
    let mut trees = FnvHashMap::<String, COITree<ExonNode, u32>>::default();
    file_path = index_dir_path.join("gtf.exon");
    ifile = File::open(file_path.to_str().unwrap()).expect("Could not open index file!");
    ireader = BufReader::new(ifile);
    let mut last_name: String = String::from("");
    let mut node_vec: Vec<IntervalNode<ExonNode, u32>> = Vec::new();
    for line in ireader.lines() {
        let line_str = line.unwrap();
        let cols: Vec<&str> = line_str.trim().split('\t').collect();
        let seq_name = cols[0];
        let exon_start: i32 = cols[1].parse().unwrap();
        let exon_end: i32 = cols[2].parse().unwrap();
        let exon_tid: i32 = cols[3].parse().unwrap();
        let exon_tpos: i32 = cols[4].parse().unwrap();
        let exon_strand: Strand = cols[5].parse().unwrap();
        let exon: ExonNode = ExonNode {
            start: exon_start,
            end: exon_end,
            tid: exon_tid,
            tpos_start: exon_tpos,
            strand: exon_strand,
        };

        if seq_name != last_name {
            // add exisiting vector to the tree and initiate a new one
            if !node_vec.is_empty() {
                trees.insert(last_name, COITree::new(node_vec.clone()));
            }
            //
            last_name = seq_name.to_string();
            node_vec.clear();
            node_vec.push(IntervalNode::new(exon_start, exon_end, exon))
        } else {
            // add to the vector
            node_vec.push(IntervalNode::new(exon_start, exon_end, exon))
        }
    }
    // add last vector to the tree
    if !node_vec.is_empty() {
        trees.insert(last_name, COITree::new(node_vec.clone()));
    }
    Ok(trees)
}

pub fn build_tree(
    ann_file_adr: &String,
    transcripts_map: &mut HashMap<String, i32>,
    transcripts: &mut Vec<String>,
    txp_lengths: &mut Vec<i32>,
    out_index_dir: Option<String>,
) -> Result<FnvHashMap<String, COITree<ExonNode, u32>>, Box<dyn Error>> {
    let mut nodes = FnvHashMap::<String, Vec<IntervalNode<ExonNode, u32>>>::default();
    let mut transcript_exons = HashMap::<String, Vec<ExonRecord>>::new();
    let a = Instant::now();
    let reader = read(ann_file_adr);
    let mut tid: i32 = 0;

    // let gtf_records_count = read(ann_file_adr).expect("Error reading file.")
    //                                          .records().count();
    let gtf_records_count = count_lines(File::open(ann_file_adr).unwrap()).unwrap();
    let pb = ProgressBar::new(gtf_records_count as u64);
    for record in reader.expect("Error reading file.").records() {
        pb.inc(1);
        let rec = record.expect("Error reading record.");
        let features = rec.attributes();
        let tname_key: String = "transcript_id".to_string();
        if rec.feature_type() == "exon" && features.contains_key(&tname_key) {
            let seqname = rec.seqname().to_string();
            // log::debug!("{:?}\t{:?}", rec.feature_type(), seqname);
            let exon_start = (*rec.start() - 1) as i32;
            let exon_end = (*rec.end() - 1) as i32;
            let exon_strand = rec.strand(); //.unwrap();
            let exon_strand = match exon_strand {
                Some(strand) => strand,
                None => {
                    log::debug!("The gtf/gff record doesn't specify the strand, will be ignored.");
                    continue;
                }
            };
            let features = rec.attributes();
            let tname = &features[&tname_key];
            if features.contains_key(&tname_key) {
                if !transcripts_map.contains_key(tname) {
                    transcripts_map.insert(tname.to_string(), tid);
                    transcripts.push(tname.to_string());
                    txp_lengths.push(0);
                    tid += 1;
                }
            }

            let exon_number = if features.contains_key("exon_number") {
                features["exon_number"].parse::<i32>().ok()
            } else if features.contains_key("exon") {
                features["exon"].parse::<i32>().ok()
            } else {
                None
            };

            transcript_exons.entry(tname.to_string()).or_default().push(ExonRecord {
                seqname,
                start: exon_start,
                end: exon_end,
                strand: exon_strand,
                exon_number,
            });
        }
    }
    pb.finish_with_message("finish reading the file");

    for tname in transcripts.iter() {
        let transcript_tid = transcripts_map[tname];
        let transcript_exon_vec = transcript_exons.get_mut(tname).expect("transcript name should have exon records");

        if transcript_exon_vec.iter().all(|exon| exon.exon_number.is_some()) {
            transcript_exon_vec.sort_by_key(|exon| exon.exon_number.unwrap());
        } else {
            transcript_exon_vec.sort_by(|a, b| {
                if a.strand == Strand::Reverse && b.strand == Strand::Reverse {
                    b.start.cmp(&a.start)
                } else {
                    a.start.cmp(&b.start)
                }
            });
        }

        let mut tpos = 0;
        let transcript_len_index = transcript_tid as usize;
        txp_lengths[transcript_len_index] = 0;
        for exon_record in transcript_exon_vec.iter() {
            let exon_len = exon_record.end - exon_record.start + 1;
            let exon = ExonNode {
                start: exon_record.start,
                end: exon_record.end,
                tid: transcript_tid,
                tpos_start: tpos,
                strand: exon_record.strand,
            };
            nodes
                .entry(exon_record.seqname.to_string())
                .or_insert(Vec::new())
                .push(IntervalNode::new(exon_record.start, exon_record.end, exon));

            tpos += exon_len;
            txp_lengths[transcript_len_index] += exon_len;
        }
    }

    log::info!("building the tree");
    let mut trees = FnvHashMap::<String, COITree<ExonNode, u32>>::default();
    for (seqname, seqname_nodes) in &nodes {
        trees.insert(seqname.to_string(), COITree::new(seqname_nodes.to_vec()));
    }
    let b = Instant::now();
    log::info!("Time to build the tree: {:?}", b - a);

    // save parsed GTF files

    if let Some(index_dir) = out_index_dir {
        log::info!("saving the GTF index");
        let index_dir_path = Path::new(&index_dir);
        fs::create_dir_all(index_dir_path).unwrap();

        let index_file_map = index_dir_path.join("gtf.map");
        let mut outfile = File::create(index_file_map.to_str().unwrap()).unwrap();
        for (seqname, seqid) in transcripts_map.iter() {
            writeln!(outfile, "{}\t{}", seqname, seqid).unwrap();
        }

        let index_file_name = index_dir_path.join("gtf.name");
        outfile = File::create(index_file_name.to_str().unwrap()).unwrap();
        for tname in transcripts.iter() {
            writeln!(outfile, "{}", tname).unwrap();
        }

        let index_file_len = index_dir_path.join("gtf.len");
        outfile = File::create(index_file_len.to_str().unwrap()).unwrap();
        for tlen in txp_lengths.iter() {
            writeln!(outfile, "{}", tlen).unwrap();
        }

        let index_file_exon = index_dir_path.join("gtf.exon");
        outfile = File::create(index_file_exon.to_str().unwrap()).unwrap();
        for (seqname, seqname_nodes) in &nodes {
            for inode in seqname_nodes.iter() {
                writeln!(
                    outfile,
                    "{}\t{}\t{}\t{}\t{}\t{}",
                    seqname, inode.metadata.start, inode.metadata.end, inode.metadata.tid, inode.metadata.tpos_start, inode.metadata.strand
                )
                .unwrap();
            }
        }
        log::info!("Done with saving the GTF index");
    }

    Ok(trees)
}
