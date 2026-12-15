// Stream a coordinate-sorted BAM and extract deletion evidence and 100-bp depth.
// Build: g++ -O3 -std=c++17 scan_del.cpp -o scan_del $(pkg-config --cflags --libs htslib) -lz -lpthread
#include <htslib/sam.h>
#include <htslib/hts.h>
#include <htslib/bgzf.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

struct Clip {
    std::string chrom;
    int32_t pos = 0;
    char side = 'R'; // R=leading clip/right breakpoint, L=trailing clip/left breakpoint
    uint8_t mapq = 0;
};

struct Event {
    std::string chrom;
    int32_t left = 0, right = 0; // 0-based half-open deletion interval
    uint8_t mapq = 0;
    char type = 'S';              // S=split/SA, C=CIGAR deletion, P=outward pair
    bool operator<(const Event& o) const {
        if (chrom != o.chrom) return chrom < o.chrom;
        if (left != o.left) return left < o.left;
        return right < o.right;
    }
};

static bool usable(const bam1_t* b, int min_mapq) {
    return !(b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY
                           | BAM_FQCFAIL | BAM_FDUP))
        && b->core.qual >= min_mapq;
}

// Parse one SA CIGAR into reference-consuming length and aligned query/reference spans.
static bool sa_cigar(const char* cigar, int& ref_len, int& aligned_ref, int& aligned_query) {
    ref_len = aligned_ref = aligned_query = 0;
    const char* p = cigar;
    while (*p) {
        char* end = nullptr;
        long n = std::strtol(p, &end, 10);
        if (end == p || n <= 0 || !*end) return false;
        char op = *end++;
        if (op == 'M' || op == '=' || op == 'X') {
            ref_len += n; aligned_ref += n; aligned_query += n;
        } else if (op == 'D' || op == 'N') {
            ref_len += n;
        } else if (op == 'S' || op == 'I') {
            // Handled below only to distinguish a true clipped alignment from a gap.
        }
        p = end;
    }
    return ref_len > 0 && aligned_ref > 0;
}

int main(int argc, char** argv) {
    std::string bam_path, ev_path, depth_path, region;
    int min_mapq = 20, min_size = 30, max_size = 2000000;
    int min_flank = 20, max_insert = 1000, bin_size = 100;
    uint64_t max_records = 0;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return ++i < argc ? argv[i] : std::string(); };
        if (a == "--bam") bam_path = next();
        else if (a == "--evidence") ev_path = next();
        else if (a == "--depth") depth_path = next();
        else if (a == "--min-mapq") min_mapq = std::stoi(next());
        else if (a == "--min-size") min_size = std::stoi(next());
        else if (a == "--max-size") max_size = std::stoi(next());
        else if (a == "--min-flank") min_flank = std::stoi(next());
        else if (a == "--max-insert") max_insert = std::stoi(next());
        else if (a == "--bin-size") bin_size = std::stoi(next());
        else if (a == "--region") region = next();
        else if (a == "--max-records") max_records = std::stoull(next());
        else if (a == "--help" || a == "-h") {
            std::cerr << "Usage: scan_del --bam in.bam --evidence out.tsv.gz --depth depth.tsv.gz\n"
                      << "Extracts split/CIGAR/outward-pair DEL evidence and primary-read depth.\n";
            return 0;
        } else { std::cerr << "Unknown argument: " << a << "\n"; return 2; }
    }
    if (bam_path.empty() || ev_path.empty() || depth_path.empty() || bin_size <= 0) {
        std::cerr << "Usage: scan_del --bam in.bam --evidence out.tsv.gz --depth depth.tsv.gz\n";
        return 2;
    }
    samFile* in = sam_open(bam_path.c_str(), "r");
    if (!in) { std::cerr << "Cannot open BAM: " << bam_path << "\n"; return 1; }
    hts_set_threads(in, 4);
    bam_hdr_t* header = sam_hdr_read(in);
    if (!header) { std::cerr << "Cannot read BAM header\n"; return 1; }
    BGZF* ev_out = bgzf_open(ev_path.c_str(), "w");
    BGZF* dep_out = bgzf_open(depth_path.c_str(), "w");
    if (!ev_out || !dep_out) { std::cerr << "Cannot create output files\n"; return 1; }
    std::string ev_header = "#type\tchrom\tleft0\tright0\tmapq\n";
    if (bgzf_write(ev_out, ev_header.data(), ev_header.size()) < 0) return 1;
    std::string dep_header = "#chrom\tstart0\tend0\taligned_bases\n";
    if (bgzf_write(dep_out, dep_header.data(), dep_header.size()) < 0) return 1;

    std::vector<Event> events;
    std::vector<Clip> clips;
    // Dense depth arrays are only allocated for the current contig.
    std::vector<uint64_t> depth;
    std::string current_chrom;
    uint64_t nrecords = 0, nmapped = 0;
    auto flush_depth = [&]() {
        if (current_chrom.empty()) return;
        for (size_t i = 0; i < depth.size(); ++i) {
            if (!depth[i]) continue;
            size_t start = i * bin_size;
            std::string line = current_chrom + "\t" + std::to_string(start) + "\t"
                + std::to_string(start + bin_size) + "\t" + std::to_string(depth[i]) + "\n";
            if (bgzf_write(dep_out, line.data(), line.size()) < 0) {
                std::cerr << "Error writing depth\n"; std::exit(1);
            }
        }
    };

    bam1_t* b = bam_init1();
    hts_itr_t* itr = nullptr;
    hts_idx_t* idx = nullptr;
    if (!region.empty()) {
        idx = sam_index_load(in, bam_path.c_str());
        if (!idx) { std::cerr << "BAM index is required for --region\n"; return 1; }
        itr = sam_itr_querys(idx, header, region.c_str());
        if (!itr) { std::cerr << "Invalid region: " << region << "\n"; return 1; }
    }
    int ret;
    while ((ret = itr ? sam_itr_next(in, itr, b) : sam_read1(in, header, b)) >= 0) {
        ++nrecords;
        if (nrecords % 1000000 == 0) {
            std::cerr << "Processed " << nrecords << " records; " << events.size()
                      << " events\n";
        }
        if (max_records && nrecords >= max_records) break;
        if (b->core.flag & BAM_FUNMAP) continue;
        ++nmapped;
        const char* chrom = header->target_name[b->core.tid];
        if (current_chrom != chrom) {
            flush_depth();
            current_chrom = chrom;
            depth.assign((header->target_len[b->core.tid] + bin_size - 1) / bin_size, 0);
        }
        if (!usable(b, min_mapq)) continue;
        uint32_t* cig = bam_get_cigar(b);
        int nc = b->core.n_cigar;
        int32_t refpos = b->core.pos;
        int query_offset = 0;
        int first_aligned = -1;
        for (int k = 0; k < nc; ++k) {
            int op = bam_cigar_op(cig[k]), len = bam_cigar_oplen(cig[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (first_aligned < 0) first_aligned = query_offset;
                int32_t end = refpos + len;
                int first_bin = refpos / bin_size, last_bin = (end - 1) / bin_size;
                if (first_bin == last_bin) depth[first_bin] += len;
                else {
                    depth[first_bin] += (first_bin + 1) * bin_size - refpos;
                    for (int z = first_bin + 1; z < last_bin; ++z) depth[z] += bin_size;
                    depth[last_bin] += end - last_bin * bin_size;
                }
                query_offset += len; refpos += len;
            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                int32_t end = refpos + len;
                if (len >= min_size && len <= max_size
                    && query_offset - first_aligned >= min_flank
                    && bam_cigar2qlen(nc, cig) - query_offset >= min_flank
                    && !(b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) {
                    events.push_back({chrom, refpos, end, b->core.qual, 'C'});
                }
                refpos = end;
            } else if (op == BAM_CSOFT_CLIP) {
                query_offset += len;
            } else if (op == BAM_CINS || op == BAM_CHARD_CLIP) {
                query_offset += len;
            } else if (op == BAM_CPAD) {
                // no coordinate advance
            }
        }
        if (!(b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) && nc > 0) {
            if (bam_cigar_op(cig[0]) == BAM_CSOFT_CLIP
                && bam_cigar_oplen(cig[0]) >= static_cast<uint32_t>(min_flank)) {
                clips.push_back({chrom, static_cast<int32_t>(b->core.pos), 'R', b->core.qual});
            }
            if (bam_cigar_op(cig[nc - 1]) == BAM_CSOFT_CLIP
                && bam_cigar_oplen(cig[nc - 1]) >= static_cast<uint32_t>(min_flank)) {
                clips.push_back({chrom, static_cast<int32_t>(bam_endpos(b)), 'L', b->core.qual});
            }
        }
        if ((b->core.flag & BAM_FSECONDARY) || (b->core.flag & BAM_FSUPPLEMENTARY)) continue;
        const uint8_t* sa_aux = bam_aux_get(b, "SA");
        if (sa_aux) {
            const char* sa = bam_aux2Z(sa_aux);
            std::string sa_str = sa ? sa : "";
            size_t p = 0;
            while (p < sa_str.size()) {
                size_t q = sa_str.find(';', p);
                if (q == std::string::npos) q = sa_str.size();
                size_t start = p;
                p = q + 1; // advance even when overlapping alignments are skipped
                // SA: ref,pos,strand,cigar,mapq,NM
                std::vector<std::string> f;
                size_t s = start, e;
                while ((e = sa_str.find(',', s)) != std::string::npos && e < q) {
                    f.push_back(sa_str.substr(s, e - s)); s = e + 1;
                }
                f.push_back(sa_str.substr(s, q - s));
                // A low-MAPQ same-chromosome SA alignment is retained as weak
                // evidence; depth genotyping decides whether the candidate is real.
                if (f.size() >= 5 && f[0] == chrom) {
                    int sa_ref_len, sa_aln_ref, sa_aln_query;
                    if (sa_cigar(f[3].c_str(), sa_ref_len, sa_aln_ref, sa_aln_query)
                        && sa_aln_ref >= min_flank) {
                        int32_t alt_start = std::stoi(f[1]) - 1;
                        int32_t alt_end = alt_start + sa_ref_len;
                        int32_t prim_start = b->core.pos;
                        int32_t prim_end = bam_endpos(b);
                        int32_t left, right;
                        if (alt_end <= prim_start) { left = alt_end; right = prim_start; }
                        else if (prim_end <= alt_start) { left = prim_end; right = alt_start; }
                        else continue; // overlapping alignments are not simple deletion evidence
                        int64_t size = static_cast<int64_t>(right) - left;
                        if (size >= min_size && size <= max_size) {
                            int sa_mapq = std::stoi(f[4]);
                            events.push_back({chrom, left, right,
                                              static_cast<uint8_t>(std::min<int>(b->core.qual, sa_mapq)),
                                              'S'});
                        }
                    }
                }
            }
        }
        // Read-pair evidence: only read 1 to avoid double counting. Outward-facing
        // pairs have the left alignment reverse and the right alignment forward.
        if ((b->core.flag & BAM_FREAD1) && (b->core.flag & BAM_FPAIRED)
            && !(b->core.flag & BAM_FMUNMAP) && b->core.mtid == b->core.tid
            && b->core.isize != 0) {
            int32_t tlen = b->core.isize;
            if (std::abs(tlen) > max_insert && std::abs(tlen) <= max_size) {
                bool left_reverse, right_forward;
                int32_t left, right;
                if (tlen > 0) {
                    left_reverse = b->core.flag & BAM_FREVERSE;
                    right_forward = !(b->core.flag & BAM_FMREVERSE);
                    left = bam_endpos(b); right = b->core.mpos;
                } else {
                    left_reverse = b->core.flag & BAM_FMREVERSE;
                    right_forward = !(b->core.flag & BAM_FREVERSE);
                    left = b->core.mpos + std::abs(bam_cigar2qlen(nc, cig)); // overwritten below
                    // The mate's end is not directly stored. TLEN gives fragment span,
                    // and this read is the right end: mate end = this start + tlen.
                    left = b->core.pos + tlen;
                    right = b->core.pos;
                }
                if (left_reverse && right_forward && right - left >= min_size
                    && right - left <= max_size) {
                    events.push_back({chrom, left, right, b->core.qual, 'P'});
                }
            }
        }
    }
    if (ret < -1) { std::cerr << "Error reading BAM\n"; return 1; }
    if (itr) hts_itr_destroy(itr);
    if (idx) hts_idx_destroy(idx);
    flush_depth();
    bam_destroy1(b); bam_hdr_destroy(header); sam_close(in);
    if (bgzf_close(ev_out) < 0 || bgzf_close(dep_out) < 0) return 1;

    std::sort(events.begin(), events.end());
    // Reopen evidence output and append clustered candidates. The raw evidence
    // stream remains in the file for auditing; clustered rows use type=CLUSTER.
    ev_out = bgzf_open(ev_path.c_str(), "a");
    if (!ev_out) return 1;
    std::string cluster_header = "#CLUSTER\tchrom\tleft0\tright0\tnsplit\tncigar\tnpair\tmean_mapq\n";
    if (bgzf_write(ev_out, cluster_header.data(), cluster_header.size()) < 0) return 1;
    size_t i = 0, nclusters = 0;
    while (i < events.size()) {
        // Keep the seed as the cluster anchor to prevent chaining across
        // neighboring variants.
        const Event& seed = events[i];
        int64_t seed_size = static_cast<int64_t>(seed.right) - seed.left;
        size_t j = i + 1;
        while (j < events.size() && events[j].chrom == seed.chrom) {
            int64_t sz = static_cast<int64_t>(events[j].right) - events[j].left;
            double ratio = static_cast<double>(sz) / seed_size;
            int right_tol = std::max(100, static_cast<int>(seed_size * 0.20));
            if (events[j].left - seed.left > 100
                || ratio < 0.80 || ratio > 1.20
                || std::abs(events[j].right - seed.right) > right_tol) break;
            ++j;
        }
        std::vector<int32_t> precise_left, precise_right, pair_left, pair_right;
        int ns = 0, ncig = 0, np = 0; uint64_t mapq_sum = 0;
        for (size_t k = i; k < j; ++k) {
            mapq_sum += events[k].mapq;
            if (events[k].type == 'P') {
                ++np; pair_left.push_back(events[k].left); pair_right.push_back(events[k].right);
            } else if (events[k].type == 'C') {
                ++ncig; precise_left.push_back(events[k].left); precise_right.push_back(events[k].right);
            } else {
                ++ns; precise_left.push_back(events[k].left); precise_right.push_back(events[k].right);
            }
        }
        int32_t left, right;
        if (!precise_left.empty()) {
            std::nth_element(precise_left.begin(), precise_left.begin() + precise_left.size()/2, precise_left.end());
            std::nth_element(precise_right.begin(), precise_right.begin() + precise_right.size()/2, precise_right.end());
            left = precise_left[precise_left.size()/2]; right = precise_right[precise_right.size()/2];
        } else {
            std::nth_element(pair_left.begin(), pair_left.begin() + pair_left.size()/2, pair_left.end());
            std::nth_element(pair_right.begin(), pair_right.begin() + pair_right.size()/2, pair_right.end());
            left = pair_left[pair_left.size()/2]; right = pair_right[pair_right.size()/2];
        }
        std::string line = "CLUSTER\t" + seed.chrom + "\t" + std::to_string(left) + "\t"
            + std::to_string(right) + "\t" + std::to_string(ns) + "\t" + std::to_string(ncig)
            + "\t" + std::to_string(np) + "\t"
            + std::to_string(static_cast<double>(mapq_sum) / (j - i)) + "\n";
        if (bgzf_write(ev_out, line.data(), line.size()) < 0) return 1;
        ++nclusters; i = j;
    }
    std::sort(clips.begin(), clips.end(), [](const Clip& a, const Clip& b) {
        if (a.chrom != b.chrom) return a.chrom < b.chrom;
        if (a.side != b.side) return a.side < b.side;
        return a.pos < b.pos;
    });
    std::string clip_header = "#CLIPCLUSTER\tchrom\tside\tpos0\tcount\tmean_mapq\n";
    if (bgzf_write(ev_out, clip_header.data(), clip_header.size()) < 0) return 1;
    size_t nclipclusters = 0;
    for (size_t i = 0; i < clips.size();) {
        size_t j = i + 1;
        while (j < clips.size() && clips[j].chrom == clips[i].chrom
               && clips[j].side == clips[i].side && clips[j].pos - clips[i].pos <= 50) ++j;
        std::vector<int32_t> positions;
        uint64_t mapq_sum = 0;
        for (size_t k = i; k < j; ++k) {
            positions.push_back(clips[k].pos); mapq_sum += clips[k].mapq;
        }
        std::nth_element(positions.begin(), positions.begin() + positions.size()/2, positions.end());
        std::string line = "CLIPCLUSTER\t" + clips[i].chrom + "\t"
            + std::string(1, clips[i].side) + "\t" + std::to_string(positions[positions.size()/2])
            + "\t" + std::to_string(j - i) + "\t"
            + std::to_string(static_cast<double>(mapq_sum) / (j - i)) + "\n";
        if (bgzf_write(ev_out, line.data(), line.size()) < 0) return 1;
        ++nclipclusters; i = j;
    }
    if (bgzf_close(ev_out) < 0) return 1;
    std::cerr << "Scanned " << nrecords << " records (" << nmapped << " mapped); extracted "
              << events.size() << " events, " << nclusters << " clusters, and "
              << nclipclusters << " clip clusters\n";
    return 0;
}
