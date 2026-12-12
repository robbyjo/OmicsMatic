/* Stream an exact 4DN Pairix interval and conditionally sample its usable contacts. */
#include <zlib.h>
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using U64 = std::uint64_t;

struct Source {
    std::string chr;
    std::string file;
    U64 lo, hi;
};
struct Counts {
    U64 all=0, short_pairs=0, usable=0, retained_usable=0, retained_short=0, retained_long=0;
};

static U64 integer(std::string_view text) {
    U64 result=0;
    auto parsed=std::from_chars(text.data(),text.data()+text.size(),result);
    if(parsed.ec!=std::errc{} || parsed.ptr!=text.data()+text.size()) throw std::runtime_error("Invalid integer");
    return result;
}

// Rejection avoids modulo bias; mt19937_64 output is specified by the C++ standard.
static U64 bounded(std::mt19937_64& rng,U64 bound) {
    if(bound==0) throw std::runtime_error("Zero random bound");
    U64 lower=static_cast<U64>(-bound)%bound;
    U64 x;
    do {x=rng();} while(x<lower);
    return x%bound;
}

static std::vector<unsigned char> anchor_bins(const std::string& peak_path,const std::string& chrom) {
    std::ifstream f(peak_path);
    if(!f) throw std::runtime_error("Cannot read original peak intervals");
    std::vector<unsigned char> bins;
    std::string ref;
    U64 start,end;
    while(f>>ref>>start>>end) {
        if(ref!=chrom) continue;
        if(end<=start) throw std::runtime_error("Non-positive peak interval");
        auto last=(end-1)/2000;
        if(last>=bins.size()) bins.resize(last+1);
        for(auto i=start/2000;i<=last;i++) bins[i]=1;
    }
    if(bins.empty()) throw std::runtime_error("Chromosome absent from original peaks");
    return bins;
}

template<class Action>
static void for_pairs(const Source& src,Action visit) {
    std::ifstream input(src.file,std::ios::binary);
    if(!input) throw std::runtime_error("BGZF group unavailable: "+src.file);
    std::array<unsigned char,65536> compressed{},decompressed{};
    std::string pending;
    U64 block_start=src.lo>>16,stop_block=src.hi>>16;
    while(input.read(reinterpret_cast<char*>(compressed.data()),18)) {
        if(compressed[0]!=31 || compressed[1]!=139 || compressed[3]!=4) throw std::runtime_error("Invalid BGZF header");
        unsigned size=unsigned(compressed[16])+256u*compressed[17]+1;
        if(size<26 || size>compressed.size()) throw std::runtime_error("Invalid BGZF block size");
        if(!input.read(reinterpret_cast<char*>(compressed.data()+18),size-18)) throw std::runtime_error("Truncated BGZF");
        z_stream state{}; state.next_in=compressed.data();state.avail_in=size;state.next_out=decompressed.data();state.avail_out=decompressed.size();
        if(inflateInit2(&state,31)!=Z_OK) throw std::runtime_error("gzip initialization failed");
        const int status=inflate(&state,Z_FINISH);inflateEnd(&state);
        if(status!=Z_STREAM_END) throw std::runtime_error("Corrupted BGZF block");
        unsigned start=block_start==(src.lo>>16)?src.lo&65535u:0;
        unsigned end=block_start==stop_block?src.hi&65535u:state.total_out;
        if(start>end || end>state.total_out) throw std::runtime_error("Pairix offset outside BGZF");
        pending.append(reinterpret_cast<char*>(decompressed.data()+start),end-start);
        std::size_t pos=0,next;
        while((next=pending.find('\n',pos))!=std::string::npos) {
            std::string_view row(pending.data()+pos,next-pos);
            std::array<std::string_view,5> fields;
            std::size_t offset=0;
            for(auto& col:fields) {
                auto delim=row.find('\t',offset);
                if(delim==row.npos) throw std::runtime_error("Invalid released pair row");
                col=row.substr(offset,delim-offset);offset=delim+1;
            }
            if(fields[1]!=src.chr || fields[3]!=src.chr) throw std::runtime_error("Pairix chromosome differs");
            U64 a=integer(fields[2]),b=integer(fields[4]);
            if(!a || !b)throw std::runtime_error("Expected positive 1-based positions");
            visit(std::min(a,b)-1,std::max(a,b)-1);
            pos=next+1;
        }
        pending.erase(0,pos);
        if(block_start==stop_block) {
            if(!pending.empty()) throw std::runtime_error("Truncated final record");
            return;
        }
        block_start+=size;
    }
    throw std::runtime_error("Missing terminal BGZF block");
}

int main(int argc,char** argv) try {
    if(argc!=10) throw std::runtime_error("Usage: study_depth MODE SOURCES PEAKS OUTDIR SEED TOTAL_ELIGIBLE TARGET DATASET SUMMARY");
    std::string mode=argv[1],outdir=argv[4],sample=argv[8];
    if(mode!="count" && mode!="sample")throw std::runtime_error("Expected count or sample");
    bool sampling=mode=="sample";
    U64 seed=integer(argv[5]),total=integer(argv[6]),target=integer(argv[7]);
    if(sampling && (target>total || target==0))throw std::runtime_error("Incompatible usable-read target");
    U64 remain=total,needed=target;
    std::mt19937_64 eligible_rng(seed),other_rng(seed^0xd1b54a32d192ed03ULL);
    std::ifstream list(argv[2]);std::ofstream summary(argv[9]);
    if(!list || !summary)throw std::runtime_error("Cannot open source list or summary");
    summary<<"chrom\tall\tshort_lt1000\teligible_2kb_and_xor\tselected_eligible\tshort_emitted\tlong_emitted\n";
    Source src;
    while(list>>src.chr>>src.file>>src.lo>>src.hi) {
        Counts n;
        auto anchors=anchor_bins(argv[3],src.chr);
        auto is_anchor=[&](U64 i){return i<anchors.size() && anchors[i];};
        std::ofstream short_out,long_out;
        if(sampling) {
            auto prefix=outdir+"/"+sample+"."+src.chr;
            short_out.open(prefix+".short.bed");long_out.open(prefix+".long.bedpe");
            if(!short_out || !long_out)throw std::runtime_error("Cannot create contact file");
        }
        for_pairs(src,[&](U64 a,U64 b) {
            n.all++;bool short_pair=b-a<1000;n.short_pairs+=short_pair;
            U64 left=a/2000,right=b/2000;
            bool eligible=!short_pair && right>left && right-left<=1000 && (is_anchor(left)||is_anchor(right));
            n.usable+=eligible;
            if(!sampling)return;
            bool keep;
            if(eligible) {
                if(!remain)throw std::runtime_error("Source count differs between passes");
                keep=needed==remain || (needed && bounded(eligible_rng,remain)<needed);
                remain--; if(keep){needed--;n.retained_usable++;}
            } else keep=bounded(other_rng,total)<target;
            if(!keep)return;
            if(short_pair){
                short_out<<src.chr<<'\t'<<a<<'\t'<<b+1<<"\tcontact\n";n.retained_short++;
            } else if(b/5000-a/5000<=200){
                long_out<<src.chr<<'\t'<<a<<'\t'<<a+1<<'\t'<<src.chr<<'\t'<<b<<'\t'<<b+1<<'\n';n.retained_long++;
            }
        });
        summary<<src.chr<<'\t'<<n.all<<'\t'<<n.short_pairs<<'\t'<<n.usable<<'\t'<<n.retained_usable<<'\t'<<n.retained_short<<'\t'<<n.retained_long<<'\n';
    }
    if(sampling && (remain || needed))throw std::runtime_error("Incomplete depth-matched sampling");
    return 0;
} catch(const std::exception& err){std::cerr<<err.what()<<'\n';return 2;}
