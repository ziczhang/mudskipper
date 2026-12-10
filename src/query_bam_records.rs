use std::convert::TryFrom;

use rust_htslib::bam::{record::Aux, record::CigarString, HeaderView, Read, Reader, Record};

#[derive(Debug)]
pub struct BAMQueryRecord {
    is_paired: bool,
    first: Vec<Record>,
    second: Vec<Record>,
}

impl BAMQueryRecord {
    //XXX: Not sure why we can't access the fields directly instead of going through these
    pub fn is_paired(&self) -> bool {
        self.is_paired
    }

    pub fn get_first(&self) -> &Vec<Record> {
        &self.first
    }

    pub fn get_second(&self) -> &Vec<Record> {
        &self.second
    }
}

pub struct BAMQueryRecordReader {
    bam_reader: Reader,
    header: HeaderView,
    last_qname: String,
    record_list: Vec<Record>,
    supp_list: Vec<Record>,
}

impl BAMQueryRecordReader {
    /// Create a new BAMQueryRecordReader that wraps htslib Reader for incremental reading of a BAM / SAM file
    ///
    /// # Arguments
    ///
    /// * `bam_filename` - Path to the BAM file.
    /// * `thread_num` - Optional number of threads to use for reading the BAM file.
    ///
    /// # Panics
    ///
    /// Panics if file isn't in BAM / SAM format or if no non-supplementary records are found in the BAM file.
    ///
    /// # Examples
    ///
    /// ```
    /// use query_bam_records::BAMQueryRecordReader;
    ///
    /// let reader = BAMQueryRecordReader::new("file.bam", Some(4));
    /// ```
    pub fn new(bam_filename: &String, thread_num: Option<usize>) -> BAMQueryRecordReader {
        let mut hts_reader = Reader::from_path(bam_filename).unwrap();
        if let Some(n_threads) = thread_num {
            hts_reader
                .set_threads(n_threads)
                .expect(&format!("Failed to set number of threads to {}", n_threads))
        }
        let header = hts_reader.header().to_owned();

        // Check to make sure we have a valid BAM / SAM file that contains at least one non-supplementary record
        // by iterating through the records until we find a "representative" record.
        let mut last_qname = String::from("");
        let mut representative_reads: Vec<Record> = Vec::new();
        let mut supplementary_reads: Vec<Record> = Vec::new();
        let mut record = Record::new();

        while let Some(res) = hts_reader.read(&mut record) {
            res.expect("Failed to parse BAM record");
            last_qname = String::from_utf8(record.qname().to_vec()).unwrap();

            // Save records and break when you find the first non-supplementary record
            if record.flags() & 0x800 != 0 {
                supplementary_reads.push(record.to_owned());
            } else {
                representative_reads.push(record.to_owned());
                break;
            }
        }

        if representative_reads.is_empty() {
            panic!("Could not find any non-supplementary records in the BAM file!");
        }

        BAMQueryRecordReader {
            bam_reader: hts_reader,
            header,
            last_qname,
            record_list: representative_reads,
            supp_list: supplementary_reads,
        }
    }

    pub fn get_header(&self) -> &HeaderView {
        &self.header
    }

    /// Create a new Record instance populating it with specific properties of sa_tag (chimeric alignment)
    ///
    /// # Arguments
    ///
    /// * `sa_tag` - SA tag string containing chimeric alignment information.
    ///
    /// # Returns
    ///
    /// A vector containing the parsed `Record` instances representing the chimeric alignments.
    ///
    /// # Examples
    ///
    /// ```
    /// use query_bam_records::BAMQueryRecordReader;
    ///
    /// let reader = BAMQueryRecordReader::new("file.bam", Some(4));
    /// let sa_tag = "1,100,+,10M2D30M,40,60;2,200,-,40M2I20M,35,50;";
    /// let records = reader.get_records_from_sa_tag(sa_tag);
    /// ```

    //XXX: Why is this not used? Can we delete it?
    #[allow(dead_code)]
    fn get_records_from_sa_tag(&self, sa_tag: &str) -> Vec<Record> {
        let mut sa_records: Vec<Record> = Vec::new();
        for aln_str in sa_tag.split(';') {
            if !aln_str.is_empty() {
                let mut brecord = Record::new();
                let tag_vec: Vec<&str> = aln_str.split(',').collect();

                // Parse the fourth value as a byte sequence to create a CigarString instance
                // If parsing fails, panic with an error message
                let cigar: CigarString = CigarString::try_from(tag_vec[3].as_bytes()).expect("Unable to parse cigar string.");

                // Relevant properties of the Record instance (brecord) are set correctly based on the information extracted from the SA tag substrings.
                // If an error occurs it was cause the program to panic
                brecord.set("".as_bytes(), Some(&cigar), "".as_bytes(), "".as_bytes());
                brecord.set_tid(self.header.tid(tag_vec[0].as_bytes()).expect("Cannot find tid for SA alignment!") as i32);
                brecord.set_pos(tag_vec[1].parse::<i64>().expect("Cannot parse position for SA alignment!") - 1);

                // Determines the orientation of the alignment (forward or reverse strand).
                if tag_vec[2].eq("-") {
                    brecord.set_reverse();
                } else {
                    brecord.unset_reverse();
                }

                // Set the mapping quality, If an error occurs it will cause the program to panic.
                brecord.set_mapq(tag_vec[4].parse::<u8>().expect("Cannot parse MAPQ for SA alignment!"));
                sa_records.push(brecord);
            }
        }
        sa_records
    }

    /// Parse the first supplementary alignment of an SA tag into a `Record` instance
    ///
    /// # Arguments
    ///
    /// * `sa_tag` - The SA tag string containing chimeric alignment information.
    ///
    /// # Returns
    ///
    /// A `Record` instance representing the first supplementary alignment, or an empty `Record`, if no alignment information is present
    ///
    /// # Panics
    ///
    /// This function panics if parsing of the SA tag or setting record properties fails.
    ///
    /// # Examples
    ///
    /// ```
    /// use query_bam_record::BAMQueryRecordReader;
    ///
    /// let reader = BAMQueryRecordReader::new("file.bam", Some(4));
    /// let sa_tag = "1,100,+,10M2D30M,40,60;2,200,-,40M2I20M,35,50;";
    /// let primary_record = reader.get_primary_record_of_sa_tag(sa_tag);
    /// ```

    //XXX: According to the BAM spec, SA alignments are in arbitrary order, so I'm not sure why Ehsan calls this the "primary record"
    fn get_primary_record_of_sa_tag(&self, sa_tag: &str) -> Record {
        let mut record = Record::new();
        if let Some(aln_str) = sa_tag.split(';').filter(|s| !s.is_empty()).next() {
            let tag_vec: Vec<&str> = aln_str.split(',').collect();

            // Parse the fourth value as a byte sequence to create a CigarString instance
            // If parsing fails, panic with an error message
            let cigar: CigarString = CigarString::try_from(tag_vec[3].as_bytes()).expect("Unable to parse cigar string.");

            // Relevant properties of the Record instance (record) are set correctly based on the information extracted from the SA tag substrings.
            // If an error occurs it will cause the program to panic.
            record.set("".as_bytes(), Some(&cigar), "".as_bytes(), "".as_bytes());
            record.set_tid(self.header.tid(tag_vec[0].as_bytes()).expect("Cannot find tid for SA alignment!") as i32);
            record.set_pos(tag_vec[1].parse::<i64>().expect("Cannot parse position for SA alignment!") - 1);

            // Determines the orientation of the alignment (forward or reverse strand).
            if tag_vec[2].eq("-") {
                record.set_reverse();
            } else {
                record.unset_reverse();
            }

            // Set the mapping quality, If an error occurs it will cause the program to panic.
            record.set_mapq(tag_vec[4].parse::<u8>().expect("Cannot parse MAPQ for SA alignment!"));
        }
        record
    }

    /// Groups the alignment records into query records based on their primary and supplementary alignments for data organization and optimization.
    ///
    /// # Returns
    ///
    /// A `Result` containing a vector of `BAMQueryRecord` instances if successful, or an error message as a `String` if there is an issue with pairing the alignments.
    ///
    /// # Example
    ///
    /// ```
    /// use query_bam_records::{BAMQueryRecordReader, BAMQueryRecord};
    ///
    /// let reader = BAMQueryRecordReader::new("file.bam", Some(4));
    /// let record_groups = reader.group_records();
    ///
    /// match record_groups {
    ///     Ok(groups) => {
    ///         for group in groups {
    ///             // Process the query records
    ///         }
    ///     }
    ///     Err(error) => {
    ///         println!("Error occurred while grouping records: {}", error);
    ///     }
    /// }
    /// ```

    fn group_records(&self) -> Result<Vec<BAMQueryRecord>, String> {
        Ok(self.group_records_by_flags())
    }

    fn records_equal(a: &Record, b: &Record) -> bool {
        a.tid() == b.tid() && a.pos() == b.pos() && a.is_reverse() == b.is_reverse() && a.cigar() == b.cigar()
    }

    fn get_integer_aux(record: &Record, tag: &[u8]) -> Option<i64> {
        match record.aux(tag) {
            Ok(Aux::I8(v)) => Some(v as i64),
            Ok(Aux::U8(v)) => Some(v as i64),
            Ok(Aux::I16(v)) => Some(v as i64),
            Ok(Aux::U16(v)) => Some(v as i64),
            Ok(Aux::I32(v)) => Some(v as i64),
            Ok(Aux::U32(v)) => Some(v as i64),
            _ => None,
        }
    }

    fn hi_tags_are_compatible(first_record: &Record, second_record: &Record) -> bool {
        match (
            BAMQueryRecordReader::get_integer_aux(first_record, b"HI"),
            BAMQueryRecordReader::get_integer_aux(second_record, b"HI"),
        ) {
            (Some(first_hi), Some(second_hi)) => first_hi == second_hi,
            _ => true,
        }
    }

    fn mate_fields_are_compatible(first_record: &Record, second_record: &Record) -> bool {
        let first_has_mate_fields = first_record.mtid() >= 0 && first_record.mpos() >= 0;
        let second_has_mate_fields = second_record.mtid() >= 0 && second_record.mpos() >= 0;

        if first_has_mate_fields && (first_record.mtid() != second_record.tid() || first_record.mpos() != second_record.pos()) {
            return false;
        }
        if second_has_mate_fields && (second_record.mtid() != first_record.tid() || second_record.mpos() != first_record.pos()) {
            return false;
        }
        true
    }

    fn records_are_valid_pair(first_record: &Record, second_record: &Record) -> bool {
        first_record.is_first_in_template()
            && second_record.is_last_in_template()
            && !first_record.is_last_in_template()
            && !second_record.is_first_in_template()
            && BAMQueryRecordReader::hi_tags_are_compatible(first_record, second_record)
            && BAMQueryRecordReader::mate_fields_are_compatible(first_record, second_record)
    }

    fn add_matching_supplementary_records(
        &self,
        record: &Record,
        record_vec: &mut Vec<Record>,
        primary_of_supp: &[Record],
        supp_assigned: &mut [bool],
    ) {
        for j in 0..supp_assigned.len() {
            if !supp_assigned[j] && BAMQueryRecordReader::records_equal(record, &primary_of_supp[j]) {
                record_vec.push(self.supp_list[j].to_owned());
                supp_assigned[j] = true;
            }
        }
    }

    fn group_records_by_flags(&self) -> Vec<BAMQueryRecord> {
        let mut record_groups: Vec<BAMQueryRecord> = Vec::new();

        // Find the "primary" record of the SA tag, or panic if there is no SA tag in the record
        let mut primary_of_supp: Vec<Record> = Vec::new();
        for supp in self.supp_list.iter() {
            if let Ok(Aux::String(sa_tag)) = supp.aux(b"SA") {
                primary_of_supp.push(self.get_primary_record_of_sa_tag(sa_tag))
            } else {
                panic!(
                    "Error reading SA tag for query {}",
                    String::from_utf8(supp.qname().to_vec()).expect("cannot find the qname!")
                );
            }
        }

        // Keep track if a particular supplementary alignment has been assigned to a primary alignment.
        let mut supp_assigned: Vec<bool> = vec![false; self.supp_list.len()];

        for record in self.record_list.iter().filter(|record| !record.is_paired()) {
            let mut first_vec: Vec<Record> = vec![record.to_owned()];
            self.add_matching_supplementary_records(record, &mut first_vec, &primary_of_supp, &mut supp_assigned);
            record_groups.push(BAMQueryRecord {
                is_paired: false,
                first: first_vec,
                second: vec![],
            });
        }

        let first_mates: Vec<(usize, &Record)> = self
            .record_list
            .iter()
            .enumerate()
            .filter(|(_, record)| record.is_paired() && record.is_first_in_template() && !record.is_last_in_template())
            .collect();
        let second_mates: Vec<(usize, &Record)> = self
            .record_list
            .iter()
            .enumerate()
            .filter(|(_, record)| record.is_paired() && record.is_last_in_template() && !record.is_first_in_template())
            .collect();

        for (first_index, first_record) in first_mates.iter() {
            for (second_index, second_record) in second_mates.iter() {
                if BAMQueryRecordReader::records_are_valid_pair(first_record, second_record) {
                    let (record_a, record_b) = if first_index <= second_index {
                        (*first_record, *second_record)
                    } else {
                        (*second_record, *first_record)
                    };
                    let mut first_vec: Vec<Record> = vec![record_a.to_owned()];
                    let mut second_vec: Vec<Record> = vec![record_b.to_owned()];
                    self.add_matching_supplementary_records(record_a, &mut first_vec, &primary_of_supp, &mut supp_assigned);
                    self.add_matching_supplementary_records(record_b, &mut second_vec, &primary_of_supp, &mut supp_assigned);
                    record_groups.push(BAMQueryRecord {
                        is_paired: true,
                        first: first_vec,
                        second: second_vec,
                    });
                }
            }
        }

        if record_groups.is_empty() && self.record_list.iter().any(|record| record.is_paired()) {
            log::warn!("Skipping query with no valid paired-end records: {}", self.last_qname);
        }

        record_groups
    }

    /// Groups the alignment records into query records based on their alignment type and matching supplementary alignments, while also handling skipped queries.
    ///
    /// # Returns
    ///
    /// A vector of `BAMQueryRecord` instances representing the grouped query records.
    ///
    /// # Examples
    ///
    /// ```
    /// use my_crate::{BAMQueryRecordReader, BAMQueryRecord};
    ///
    /// let reader = BAMQueryRecordReader::new("file.bam", Some(4));
    /// let record_groups = reader.group_records_skip();
    ///
    /// for group in record_groups {
    ///     // Process the query records
    /// }
    /// ```

    fn group_records_skip(&self) -> Vec<BAMQueryRecord> {
        self.group_records_by_flags()
    }

    /// Retrieves the next set of query records from the BAM reader and handle the retrieval and grouping of BAM records based on their query names.
    ///
    /// # Returns
    ///
    /// - `Ok(Some(query_records))`: If there are more query records available, returns the vector of query records.
    /// - `Ok(None)`: If there are no more query records available.
    /// - `Err(error)`: If there is an error while reading the BAM record or grouping the records.
    ///
    /// # Examples
    ///
    /// ```
    /// use my_crate::{BAMQueryRecordReader, BAMQueryRecord};
    ///
    /// let mut reader = BAMQueryRecordReader::new("file.bam", Some(4));
    ///
    /// match reader.get_next_query_records() {
    ///     Ok(Some(query_records)) => {
    ///         for group in query_records {
    ///             // Process the query records
    ///         }
    ///     }
    ///     Ok(None) => {
    ///         println!("No more query records");
    ///     }
    ///     Err(error) => {
    ///         println!("Error occurred: {}", error);
    ///     }
    /// }
    /// ```

    pub fn get_next_query_records(&mut self) -> Result<Option<Vec<BAMQueryRecord>>, String> {
        let mut brecord = Record::new();
        let _query_records: Vec<BAMQueryRecord>;
        while let Some(res) = self.bam_reader.read(&mut brecord) {
            res.expect("Failed to parse BAM record");

            // Extract the query name
            let qname = String::from_utf8(brecord.qname().to_vec()).unwrap();
            if qname != self.last_qname {
                // process the previous group
                match self.group_records() {
                    Ok(query_records) => {
                        self.last_qname = qname;
                        self.record_list.clear();
                        self.supp_list.clear();
                        if brecord.flags() & 0x800 != 0 {
                            self.supp_list.push(brecord.to_owned());
                        } else {
                            self.record_list.push(brecord.to_owned());
                        }
                        return Ok(Some(query_records));
                    }
                    Err(e) => return Err(e),
                };
            } else {
                // The current record belongs to the same query
                // Add the current record to the appropriate list based on the "supplementary" flag
                if brecord.flags() & 0x800 != 0 {
                    self.supp_list.push(brecord.to_owned());
                } else {
                    self.record_list.push(brecord.to_owned());
                }
            }
        }

        match self.group_records() {
            Ok(query_records) => {
                // reset the record and supplementary lists
                self.record_list.clear();
                self.supp_list.clear();
                if query_records.is_empty() {
                    Ok(None)
                } else {
                    Ok(Some(query_records))
                }
            }
            Err(e) => Err(e),
        }
    }

    /// Retrieves the next set of query records from the BAM reader, while skipping queries that cannot be grouped.
    ///
    /// # Returns
    ///
    /// - `Some(query_records)`: If there are more query records available, returns the vector of query records.
    /// - `None`: If there are no more query records available.
    ///
    /// # Examples
    ///
    /// ```
    /// use my_crate::{BAMQueryRecordReader, BAMQueryRecord};
    ///
    /// let mut reader = BAMQueryRecordReader::new("file.bam", Some(4));
    ///
    /// while let Some(query_records) = reader.get_next_query_records_skip() {
    ///     for group in query_records {
    ///         // Process the query records
    ///     }
    /// }
    /// ```

    pub fn get_next_query_records_skip(&mut self) -> Option<Vec<BAMQueryRecord>> {
        let mut brecord = Record::new();
        let query_records: Vec<BAMQueryRecord>;

        // Iterate through the BAM file and read each record
        while let Some(res) = self.bam_reader.read(&mut brecord) {
            res.expect("Failed to parse BAM record");
            let qname = String::from_utf8(brecord.qname().to_vec()).unwrap();
            if qname != self.last_qname {
                // A new query has started, so process the previous group of query records
                query_records = self.group_records_skip();

                // Reset to prepare for processing a new query.
                self.last_qname = qname;
                self.record_list.clear();
                self.supp_list.clear();

                // Add the current record.
                if brecord.flags() & 0x800 != 0 {
                    self.supp_list.push(brecord.to_owned());
                } else {
                    self.record_list.push(brecord.to_owned());
                }
                return Some(query_records);
            } else {
                if brecord.flags() & 0x800 != 0 {
                    self.supp_list.push(brecord.to_owned());
                } else {
                    self.record_list.push(brecord.to_owned());
                }
            }
        }
        // Process the last group of query records and reset members for the next iteration, if it happens
        query_records = self.group_records_skip();
        self.record_list.clear();
        self.supp_list.clear();
        if query_records.is_empty() {
            None
        } else {
            Some(query_records)
        }
    }
}
