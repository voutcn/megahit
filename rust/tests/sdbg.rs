use megahit::forward_lookup::ForwardLookup;
use megahit::kmer_counter::{KmerCounterOptions, count};
use megahit::rank_select::PackedRankSelect;
use megahit::read_lib::SequenceLibCollection;
use megahit::read_to_sdbg::{Read2SdbgOptions, run as run_read2sdbg};
use megahit::sdbg::{
    MAX_MULTIPLICITY, MAX_SMALL_MUL, NULL_ID, SMALL_MUL_SENTINEL, Sdbg, SdbgBucketRecord, SdbgItem,
    SdbgMeta,
};
use megahit::sequence::parse_fastx;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const GRAPH_SDBG_RECORDS: &str = "64080 0 0 2 1 0
59715 0 8 1 0 0
58618 0 10 1 0 0
42254 0 12 1 0 0
37945 0 14 1 0 0
37865 0 16 1 0 0
20708 0 18 1 0 0
20389 0 20 1 0 0
17299 0 22 1 0 0
16020 0 24 1 0 0
14654 0 26 1 0 0
3663 0 28 1 0 0";
const GRAPH_SDBG_DATA: &str = "2104000050fa100414041104140413041404130413041204120411041202";
const FULL_SDBG_RECORDS: &str = "64080 0 0 2 1 2
59715 0 12 1 0 1
58618 0 16 1 0 1
42254 0 20 1 0 1
37945 0 24 1 0 1
37865 0 28 1 0 1
20708 0 32 1 0 1
20389 0 36 1 0 1
17299 0 40 1 0 1
16020 0 44 1 0 1
14654 0 48 1 0 1
3663 0 52 1 0 1";
const FULL_SDBG_DATA: &str = "21ff5802000050fa10ff580214ff580211ff580214ff580213ff580214ff580213ff580213ff580212ff580212ff580211ff580212ff2c01";
const MIXED_SDBG_RECORDS: &str = "64080 0 0 2 1 2
59715 0 12 1 0 1
42254 0 16 1 1 1
20389 0 24 1 0 1
16020 0 28 1 0 1
62583 0 32 1 0 0
59541 0 34 1 0 0
59242 0 36 1 0 0
58674 0 38 1 0 0
58466 0 40 1 0 0
57576 0 42 1 0 0
56950 0 44 1 0 0
56761 0 46 1 0 0
56553 0 48 1 0 0
56182 0 50 1 0 0
55965 0 52 1 0 0
54516 0 54 1 0 0
53724 0 56 1 0 0
52881 0 58 1 0 0
52711 0 60 1 0 0
52663 0 62 1 0 0
51384 0 64 1 0 0
47436 0 66 1 0 0
47162 0 68 1 0 0
46958 0 70 1 0 0
43476 0 72 1 0 0
42835 0 74 1 0 0
41558 0 76 1 0 0
40361 0 78 1 0 0
40271 0 80 1 0 0
38281 0 82 1 0 0
38088 0 84 1 0 0
37427 0 86 1 0 0
37256 0 88 1 0 0
36062 0 90 1 0 0
36059 0 92 1 0 0
35715 0 94 1 0 0
35160 0 96 1 0 0
35107 0 98 1 0 0
34915 0 100 1 0 0
34355 0 102 1 0 0
33698 0 104 1 0 0
31194 0 106 1 0 0
30522 0 108 1 0 0
30436 0 110 1 0 0
30375 0 112 1 0 0
30013 0 114 1 0 0
29604 0 116 1 0 0
28123 0 118 1 0 0
27253 0 120 1 0 0
25399 0 122 1 0 0
25160 0 124 1 0 0
25112 0 126 1 0 0
22674 0 128 1 0 0
22052 0 130 1 0 0
21457 0 132 1 0 0
21282 0 134 1 0 0
20295 0 136 1 0 0
19595 0 138 1 0 0
18637 0 140 1 0 0
18291 0 142 1 0 0
17953 0 144 1 0 0
15645 0 146 1 0 0
14919 0 148 1 0 0
14885 0 150 1 0 0
14237 0 152 1 0 0
14045 0 154 1 0 0
13177 0 156 1 0 0
13165 0 158 1 0 0
12846 0 160 1 0 0
11859 0 162 1 0 0
11790 0 164 1 0 0
9570 0 166 1 0 0
9356 0 168 1 0 0
9014 0 170 1 0 0
8928 0 172 1 0 0
8588 0 174 1 0 0
7630 0 176 1 0 0
6349 0 178 1 0 0
6278 0 180 1 0 0
3721 0 182 1 0 0
59679 0 184 1 0 0
56210 0 186 1 0 0
31000 0 188 1 0 0
2964 0 190 1 0 0
56902 0 192 1 0 0
49893 0 194 1 0 0
42108 0 196 1 1 0
28232 0 202 1 1 0";
const MIXED_SDBG_DATA: &str = "21ff2c01000050fa10ff2c0114ff2c0124ff2c0103000ea510ff2c0112ff2c011101110112011301120113011101130112011101120112011401120111011101110111011101120112011301140114011301110114011101140112011101110113011201120111011401140111011401130113011401140114011101120111011201130114011301120112011301140113011201140111011401140113011301120111011301130113011201140113011201130112011301110112011401140110011001240103007ca424010300486e";

const NORMAL_EDGES: &str = "5150d4ba020010c045ad6bb202001005ebebf2af020040a11414b5ae020000704151eb9a020000472f00148f0300902c0545ad6b0200001c0b00c563030020cbff07c759030000ebb2bc00500300a06bbc00503c030060b2eb9a2c2f0300405151eb9a2c0200404150d4ba260200c05136acff1f0200d05aacff1f1c02005036ffc171160300c0fa07c759140300e0ff2c2f00140300e09aba26cb0b030050d40debff070200b096aec9f202030010b56bb2bc00030040ad9a2c2f00030050eb26cb0b000300d0ba5914babe020000c7ad6bb2bc020000451685aeaf0200c071afcbbfa6020080aebe2eff9a020010ba0240f1980200c0f2c0e4a77102009006fabafc6b020050e800148f690200202f4c7e1a67020060000939ff5b0200906c00c5635a0200c00b004741510200505914babe2e0200c059";
const NORMAL_CANDIDATES: &str = "6400000042ceff96c11c265b16caf6600240f198b5aec9f2057014140000009564000000ebe8f2af709c45a1d9b0fe7f3a646c6b1a67c8bc69004c7e000000f8";
const LARGE_EDGES: &str = "2c0150d42c01d4ba2c0114ba2c0114b52c0145ad2c0145a12c01709c2c01c1712c01ad6b2c011c672c0141512c0100502c019c452c0105452c0102402c012c2f2c019a2c2c01ba262c0171162c0159142c01cb0b2c01f2022c01bc002c012f002c010b00";
const K31_EDGES: &str = "ad6bb2bc011c054502000000ebebf2af709c45a102000000fabafcab1c6751e802000000afcbbfaa711685ae02000000ebf2afaa9c45a1eb020000004151eb9a5555004702000000cbbfaa6a1685aeaf02000000b2bc00500545ad6b02000000c9f202401414b5ae02000000eb9a2c2f004741510200000051eb9a2c550047410200000050d4ba265515c05102000000ba26cb0bc05150d402000000aec9f202701414b5020000006bb2bc001c0545ad020000009a2c2f00474151eb0200000026cb0b005150d4ba02000000";
const K255_EDGES: &str = "3913edd3f97748b05b991e18c96a3bb0521b520007869a15d2e42215b99752c115e9862a3e712858df8b6e6634cc8da1a348acd726eee68b8b4cb9f02456a28301000000756ae7cd91ce1d3d644467f0c5de351d8dcce328461d08b5d7b243666d94abda7a29915777e478bc596d2fab7a1b7aab13569cff4b991af1de2290db843b93f101000000e3199cca13edd3417748b039991e18f96a3bb05b1b5200c9869a1552e42215079752c1d2e9862ab9712858158b6e663ecc8da1df48acd734eee68ba34cb9f026010000001d349ec19b33d13e917f8704bb95e98190acb60321b521057160a8592c4d2e52927b291555916ea8e6138782fabde8664dc3dc18388ac47a6fe26ebeb8c8940b01000000f97748b05b991e18c96a3bb0521b520007869a15d2e42215b99752c115e9862a3e712858df8b6e6634cc8da1a348acd726eee68b8b4cb9f02456a283e476db8c0100000077f4d4a99dc1473ad77490118fa3147b20d436320e991975ae6a5fcb445eb551e3f1eaa5bdacde91e8ad66b571feeb6d6ac44f58406e2f654cc67b8bf8e210ee01000000349ec1a933d13e1d7f87049b95e98191acb603bbb521059060a859214d2e52717b29152c916ea89213878255bde866e6c3dc18fa8ac47a4de26ebe38c8940b6f010000004467f091de351d64cce328c51d08b58db243664694abdad72991576de478bc7a6d2fab771b7aab59569cff7a991af1132290db4b3b93f1de34be38843c5cc99b01000000b44f078d21c1e64c7a60e4dfedc06e65480124ab6a56486d8b541c184a054b931baae45ea16055a4ba99f9c437867e2fb15ed3309b2f8e22e5c29bb8890e2e3201000000a776de8ce9dcd1534674061fec5dd341c83c8e52d48150db2d3b646646b9aa7d971279d5478ec7abd5f6b27ab7a1b79a61c5f9af94a9113f2d02b9bdb83319ef010000009d37638877f4d4a99dc1473ad77490118fa3147b20d436320e991975ae6a5fcb445eb551e3f1eaa5bdacde91e8ad66b571feeb6d6ac44f58406e2f654cc67b8b01000000338618794f9dda797ca473470719d1194ab1774d6d23f33899510742f6b5ec90551be5aaaf5e4ae4ea1d391e6a56dbcbbfde86defc8415e7f652a646bcb708e401000000fb74d078126cce440746fe1d0eec56a61440b2da6685d48648c581a154b034b9a14aeea50a5645ba9b994f1c63e8f7a2eb350d73f9e228122ebc89bbe8e0225301000000c1473a777490119da3147bd7d436328f991975206a5fcb0e5eb551aef1eaa544acde91e3ad66b5bdfeeb6de8c44f58716e2f656ac67b8b40e210ee4c256fd2f801000000ce1d3d754467f091de351d64cce328c51d08b58db243664694abdad72991576de478bc7a6d2fab771b7aab59569cff7a991af1132290db4b3b93f1de34be388401000000ce44fb74fe1d126c56a60746b2da0eecd486144081a1668534b948c5eea554b045baa14a4f1c0a56f7a29b990d7363e82812eb3589bbf9e222532ebc8995e8e001000000fe1d126c56a60746b2da0eecd486144081a1668534b948c5eea554b045baa14a4f1c0a56f7a29b990d7363e82812eb3589bbf9e222532ebc8995e8e0b9dd362301000000e9dcd1534674061fec5dd341c83c8e52d48150db2d3b646646b9aa7d971279d5478ec7abd5f6b27ab7a1b79a61c5f9af94a9113f2d02b9bdb83319ef49e38b4301000000e64cb44fe4df21c16e657a6024abedc0486d48011c186a564b938b54e45e4a0555a41baaf9c4a1607e2fba99d33037868e22b15e9bb89b2f2e32e5c29258890e01000000a473474f19d1197cb1774d0723f3384a5107426db5ec90991be5aaf65e4ae4551d391eaf56dbcbeade86de6a8415e7bf52a646fcb708e4f6e1ce64bc268d2f0e0100000021c1e64c7a60e4dfedc06e65480124ab6a56486d8b541c184a054b931baae45ea16055a4ba99f9c437867e2fb15ed3309b2f8e22e5c29bb8890e2e326d33925801000000119dc1477bd77490328fa3147520d436cb0e991951ae6a5fa5445eb591e3f1eab5bdacde6de8ad665871feeb656ac44f8b406e2fee4cc67bd2f8e210f170256f010000007ca473470719d1194ab1774d6d23f33899510742f6b5ec90551be5aaaf5e4ae4ea1d391e6a56dbcbbfde86defc8415e7f652a646bcb708e40ee1ce64f2268d2f01000000de8c2146d153a776061fe9dcd34146748e52ec5d50dbc83c6466d481aa7d2d3b79d546b9c7ab9712b27a478eb79ad5f6f9afb7a1113f61c5b9bd94a919ef2d0201000000126cce440746fe1d0eec56a61440b2da6685d48648c581a154b034b9a14aeea50a5645ba9b994f1c63e8f7a2eb350d73f9e228122ebc89bbe8e02253362389950100000013edd3417748b039991e18f96a3bb05b1b5200c9869a1552e42215079752c1d2e9862ab9712858158b6e663ecc8da1df48acd734eee68ba34cb9f02656a2838b010000009b33d13e917f8704bb95e98190acb60321b521057160a8592c4d2e52927b291555916ea8e6138782fabde8664dc3dc18388ac47a6fe26ebeb8c8940b4862253a010000009ec1a93cd13e1d3487049b33e981917fb603bb95210590aca85921b52e52716029152c4d6ea8927b87825591e866e613dc18fabdc47a4dc36ebe388a940b6fe2010000009dc1473ad77490118fa3147b20d436320e991975ae6a5fcb445eb551e3f1eaa5bdacde91e8ad66b571feeb6d6ac44f58406e2f654cc67b8bf8e210ee70256fd2010000007748b039991e18f96a3bb05b1b5200c9869a1552e42215079752c1d2e9862ab9712858158b6e663ecc8da1df48acd734eee68ba34cb9f02656a2838b76db8c2401000000d4a99d37473a77f490119dc1147bd77436328fa3197520d45fcb0e99b551ae6aeaa5445ede91e3f166b5bdaceb6de8ad4f5871fe2f656ac47b8b406e10ee4cc601000000d13e1d3487049b33e981917fb603bb95210590aca85921b52e52716029152c4d6ea8927b87825591e866e613dc18fabdc47a4dc36ebe388a940b6fe2253ab8c8010000009dda7933a473474f19d1197cb1774d0723f3384a5107426db5ec90991be5aaf65e4ae4551d391eaf56dbcbeade86de6a8415e7bf52a646fcb708e4f6e1ce64bc010000008d67702a4cb44f07df21c1e6657a60e4abedc06e6d480124186a5648938b541c5e4a054ba41baae4c4a160552fba99f93037867e22b15ed3b89b2f8e32e5c29b0100000076de8c21dcd153a774061fe95dd341463c8e52ec8150dbc83b6466d4b9aa7d2d1279d5468ec7ab97f6b27a47a1b79ad5c5f9afb7a9113f6102b9bd943319ef2d010000004674061fec5dd341c83c8e52d48150db2d3b646646b9aa7d971279d5478ec7abd5f6b27ab7a1b79a61c5f9af94a9113f2d02b9bdb83319ef49e38b43c7c395bc01000000f091ce1d1d64446728c5de35b58dcce366461d08dad7b243576d94abbc7a2991ab77e478ab596d2fff7a1b7af113569cdb4b991af1de229038843b93c99b34be0100000033d13e1d7f87049b95e98191acb603bbb521059060a859214d2e52717b29152c916ea89213878255bde866e6c3dc18fa8ac47a4de26ebe38c8940b6f62253ab801000000d341e319b03913ed18f97748b05b991e00c96a3b15521b521507869ac1d2e4222ab997525815e986663e7128a1df8b6ed734cc8d8ba348acf026eee6838b4cb90100000079338618474f9dda197ca4734d0719d1384ab177426d23f390995107aaf6b5ece4551be51eaf5e4acbea1d39de6a56dbe7bfde8646fc8415e4f652a664bcb7080100000048b039131e18f9773bb05b995200c96a9a15521b2215078652c1d2e4862ab997285815e96e663e718da1df8bacd734cce68ba348b9f026eea2838b4cdb8c24560100000067702a0fb44f078d21c1e64c7a60e4dfedc06e65480124ab6a56486d8b541c184a054b931baae45ea16055a4ba99f9c437867e2fb15ed3309b2f8e22e5c29bb8010000004cb44f07df21c1e6657a60e4abedc06e6d480124186a5648938b541c5e4a054ba41baae4c4a160552fba99f93037867e22b15ed3b89b2f8e32e5c29b58890e2e0100000074d078066cce44fb46fe1d12ec56a60740b2da0e85d48614c581a166b034b9484aeea5545645baa1994f1c0ae8f7a29b350d7363e22812ebbc89bbf9e022532e01000000917f8704bb95e98190acb60321b521057160a8592c4d2e52927b291555916ea8e6138782fabde8664dc3dc18388ac47a6fe26ebeb8c8940b4862253a486eb7cd01000000";

static NEXT_TEMP_DIR: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "megahit-sdbg-{}-{}",
            std::process::id(),
            NEXT_TEMP_DIR.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn hex_bytes(hex: &str) -> Vec<u8> {
    assert_eq!(hex.len() % 2, 0);
    hex.as_bytes()
        .chunks_exact(2)
        .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
        .collect()
}

fn suffixed(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = prefix.as_os_str().to_os_string();
    path.push(suffix);
    path.into()
}

fn write_sdbg(prefix: &Path, k: usize, records: &str, data_hex: &str) {
    let mut metadata = format!("k {k}\nwords_per_tip_label 1\nnum_buckets 65536\nnum_files 1\n");
    for line in records.lines() {
        metadata.push_str(line);
        metadata.push('\n');
    }
    let null = usize::MAX.to_string();
    for _ in records.lines().count()..65536 {
        writeln!(metadata, "{null} {null} 0 0 0 0").unwrap();
    }
    fs::write(suffixed(prefix, ".sdbg_info"), metadata).unwrap();
    fs::write(suffixed(prefix, ".sdbg.0"), hex_bytes(data_hex)).unwrap();
}

fn ascii_label(graph: &Sdbg, edge: u64) -> Vec<u8> {
    graph
        .get_label(edge)
        .into_iter()
        .map(|base| b"ACGT"[base as usize - 1])
        .collect()
}

#[test]
fn sdbg_item_matches_cpp_bit_layout_and_sentinels() {
    assert_eq!(MAX_SMALL_MUL, 254);
    assert_eq!(SMALL_MUL_SENTINEL, 255);
    assert_eq!(MAX_MULTIPLICITY, 65535);
    for (w, last, tip, mul, bytes) in [
        (0, 0, 0, 0, [0x00, 0x00]),
        (9, 0, 0, 0, [0x09, 0x00]),
        (5, 1, 0, 254, [0x15, 0xfe]),
        (10, 0, 1, 255, [0x2a, 0xff]),
        (7, 1, 1, 1, [0x37, 0x01]),
    ] {
        let item = SdbgItem::new(w, last, tip, mul);
        assert_eq!((item.w, item.last, item.tip, item.mul), (w, last, tip, mul));
        assert_eq!(item.to_le_bytes(), bytes);
        assert_eq!(SdbgItem::from_le_bytes(bytes), item);
    }
}

#[test]
fn metadata_sorts_records_and_recomputes_aggregates() {
    let mut first = SdbgBucketRecord {
        bucket_id: 2,
        file_id: 1,
        starting_offset: 20,
        num_items: 3,
        num_tips: 1,
        num_large_mul: 1,
        ones_in_last: 2,
        ..Default::default()
    };
    first.num_w[2] = 2;
    first.num_w[7] = 1;
    let mut second = SdbgBucketRecord {
        bucket_id: 1,
        file_id: 0,
        starting_offset: 10,
        num_items: 2,
        num_tips: 2,
        ones_in_last: 1,
        ..Default::default()
    };
    second.num_w[1] = 2;
    let mut third = SdbgBucketRecord {
        bucket_id: 3,
        file_id: 0,
        starting_offset: 0,
        num_items: 4,
        num_large_mul: 2,
        ones_in_last: 3,
        ..Default::default()
    };
    third.num_w[4] = 4;
    let meta = SdbgMeta::from_bucket_records(
        vec![first, SdbgBucketRecord::default(), second, third],
        21,
        2,
    );
    assert_eq!(meta.k(), 21);
    assert_eq!(meta.words_per_tip_label(), 2);
    assert_eq!(meta.bucket_count(), 4);
    assert_eq!(meta.item_count(), 9);
    assert_eq!(meta.tip_count(), 3);
    assert_eq!(meta.large_mul_count(), 3);
    assert_eq!(meta.ones_in_last(), 6);
    assert_eq!(meta.num_files(), 2);
    assert_eq!(meta.w_count(1), 2);
    assert_eq!(meta.w_count(2), 2);
    assert_eq!(meta.w_count(4), 4);
    assert_eq!(meta.w_count(7), 1);
    assert_eq!(meta.w_count(8), 0);
    assert_eq!(
        meta.bucket_records()
            .iter()
            .map(|record| (
                record.bucket_id,
                record.accumulate_item_count,
                record.accumulate_tip_count
            ))
            .collect::<Vec<_>>(),
        vec![(3, 5, 3), (1, 0, 0), (2, 2, 2), (NULL_ID, 0, 0)]
    );

    let mut serialized = Vec::new();
    meta.serialize(&mut serialized).unwrap();
    assert_eq!(
        String::from_utf8(serialized.clone()).unwrap(),
        format!(
            "k 21\nwords_per_tip_label 2\nnum_buckets 4\nnum_files 2\n3 0 0 4 0 2\n1 0 10 2 2 0\n2 1 20 3 1 1\n{0} {0} 0 0 0 0\n",
            NULL_ID
        )
    );
    let restored = SdbgMeta::deserialize(&mut serialized.as_slice()).unwrap();
    assert_eq!(restored.item_count(), 9);
    assert_eq!(restored.tip_count(), 3);
    assert_eq!(restored.large_mul_count(), 3);
    assert_eq!(restored.ones_in_last(), 0);
    assert_eq!(restored.w_count(1), 0);
    assert_eq!(
        restored.bucket_records(),
        meta.bucket_records()
            .iter()
            .map(|record| {
                SdbgBucketRecord {
                    ones_in_last: 0,
                    num_w: [0; 9],
                    ..record.clone()
                }
            })
            .collect::<Vec<_>>()
    );
    let mut round_trip = Vec::new();
    restored.serialize(&mut round_trip).unwrap();
    assert_eq!(round_trip, serialized);
}

#[test]
fn sdbg_loads_tips_traverses_simple_paths_and_reverse_complements() {
    let temp = TempDir::new();
    let prefix = temp.path("graph");
    write_sdbg(&prefix, 9, GRAPH_SDBG_RECORDS, GRAPH_SDBG_DATA);
    let graph = Sdbg::load_from_file(&prefix).unwrap();
    assert_eq!(graph.k(), 9);
    assert_eq!(graph.size(), 13);

    let expected = [
        (
            "GTTACGTAA",
            2,
            true,
            false,
            true,
            2,
            Some(1),
            Some(3),
            Some(0),
        ),
        (
            "GGTTACGTA",
            1,
            true,
            false,
            true,
            4,
            Some(9),
            Some(0),
            Some(3),
        ),
        (
            "AACCGGTTA",
            2,
            true,
            false,
            true,
            4,
            None,
            Some(4),
            Some(10),
        ),
        (
            "TTACGTAAC",
            2,
            true,
            false,
            true,
            4,
            Some(0),
            Some(5),
            Some(1),
        ),
        (
            "ACCGGTTAC",
            3,
            true,
            false,
            true,
            4,
            Some(2),
            Some(6),
            Some(8),
        ),
        (
            "TACGTAACC",
            3,
            true,
            false,
            true,
            4,
            Some(3),
            Some(7),
            Some(9),
        ),
        (
            "CCGGTTACG",
            4,
            true,
            false,
            true,
            4,
            Some(4),
            Some(9),
            Some(7),
        ),
        (
            "ACGTAACCG",
            3,
            true,
            false,
            true,
            4,
            Some(5),
            Some(8),
            Some(6),
        ),
        (
            "CGTAACCGG",
            4,
            true,
            false,
            true,
            4,
            Some(7),
            Some(10),
            Some(4),
        ),
        (
            "CGGTTACGT",
            1,
            true,
            false,
            true,
            4,
            Some(6),
            Some(1),
            Some(5),
        ),
        ("GTAACCGGT", 4, true, false, true, 4, Some(8), None, Some(2)),
        ("AAACCGGTT", 1, false, true, false, 4, None, None, None),
        ("TAACCGGTT", 0, true, false, false, 4, None, None, None),
    ];
    for (edge, (label, w, last, tip, valid, mul, prev, next, reverse)) in
        expected.into_iter().enumerate()
    {
        let edge = edge as u64;
        assert_eq!(ascii_label(&graph, edge), label.as_bytes());
        assert_eq!(graph.get_w(edge), w);
        assert_eq!(graph.is_last(edge), last);
        assert_eq!(graph.is_tip(edge), tip);
        assert_eq!(graph.is_valid_edge(edge), valid);
        assert_eq!(graph.edge_multiplicity(edge), mul);
        assert_eq!(graph.prev_simple_path_edge(edge), prev);
        assert_eq!(graph.next_simple_path_edge(edge), next);
        assert_eq!(graph.reverse_complement(edge), reverse);
    }
}

macro_rules! short_k_reverse_complement_fixture {
    ($name:ident, $k:expr, $left_bucket:expr, $right_bucket:expr, $left_label:expr, $right_label:expr, $data:expr) => {
        #[test]
        fn $name() {
            let temp = TempDir::new();
            let prefix = temp.path("short-k");
            let records = format!("{} 0 0 1 0 0\n{} 0 2 1 0 0", $left_bucket, $right_bucket);
            write_sdbg(&prefix, $k, &records, $data);
            let graph = Sdbg::load_from_file(&prefix).unwrap();
            assert_eq!(graph.size(), 2);
            assert_eq!(graph.k(), $k);
            assert_eq!(ascii_label(&graph, 0), $left_label);
            assert_eq!(ascii_label(&graph, 1), $right_label);
            assert_eq!(graph.reverse_complement(0), Some(1));
            assert_eq!(graph.reverse_complement(1), Some(0));
        }
    };
}

short_k_reverse_complement_fixture!(
    short_k1_reverse_complement_uses_left_aligned_bucket_prefix,
    1,
    16384,
    32768,
    b"C",
    b"G",
    "12011301"
);
short_k_reverse_complement_fixture!(
    short_k3_reverse_complement_uses_left_aligned_bucket_prefix,
    3,
    0,
    64512,
    b"AAA",
    b"TTT",
    "11011401"
);
short_k_reverse_complement_fixture!(
    short_k5_reverse_complement_uses_left_aligned_bucket_prefix,
    5,
    21824,
    43648,
    b"CCCCC",
    b"GGGGG",
    "12011301"
);
short_k_reverse_complement_fixture!(
    short_k7_reverse_complement_uses_left_aligned_bucket_prefix,
    7,
    21844,
    43688,
    b"CCCCCCC",
    b"GGGGGGG",
    "12011301"
);

#[test]
fn sdbg_loads_sparse_and_full_large_multiplicities() {
    let temp = TempDir::new();
    let sparse_prefix = temp.path("sparse");
    write_sdbg(&sparse_prefix, 9, MIXED_SDBG_RECORDS, MIXED_SDBG_DATA);
    let sparse = Sdbg::load_from_file(&sparse_prefix).unwrap();
    assert_eq!(sparse.size(), 90);
    for (edge, multiplicity) in [
        (0, 1),
        (20, 300),
        (26, 300),
        (36, 1),
        (60, 300),
        (86, 300),
        (88, 300),
        (89, 300),
    ] {
        assert_eq!(sparse.edge_multiplicity(edge), multiplicity);
    }
    assert_eq!(ascii_label(&sparse, 20), b"AACCGGTTA");
    assert_eq!(ascii_label(&sparse, 36), b"AAGACGTGC");
    assert_eq!(ascii_label(&sparse, 86), b"GTAACCGGT");

    let full_prefix = temp.path("full");
    write_sdbg(&full_prefix, 9, FULL_SDBG_RECORDS, FULL_SDBG_DATA);
    let full = Sdbg::load_from_file(&full_prefix).unwrap();
    assert_eq!(full.size(), 13);
    assert_eq!(full.edge_multiplicity(0), 300);
    for edge in 1..13 {
        assert_eq!(full.edge_multiplicity(edge), 600);
    }
    assert_eq!(full.reverse_complement(1), Some(3));
    assert_eq!(ascii_label(&full, 11), b"AAACCGGTT");
}

fn expected_edges_info(k: usize, words_per_edge: usize, edge_bytes: &[u8]) -> String {
    let record_bytes = words_per_edge * 4;
    assert_eq!(edge_bytes.len() % record_bytes, 0);
    let mut records = BTreeMap::<usize, usize>::new();
    for record in edge_bytes.chunks_exact(record_bytes) {
        let first = u32::from_le_bytes(record[..4].try_into().unwrap());
        *records.entry((first >> 16) as usize).or_default() += 1;
    }
    let mut offsets = BTreeMap::new();
    let mut next_offset = 0;
    for record in edge_bytes.chunks_exact(record_bytes) {
        let first = u32::from_le_bytes(record[..4].try_into().unwrap());
        let bucket = (first >> 16) as usize;
        offsets.entry(bucket).or_insert(next_offset);
        next_offset += 1;
    }
    let mut expected = format!(
        "kmer_size {k}\nwords_per_edge {words_per_edge}\nnum_files 1\nnum_buckets 65536\nnum_edges {next_offset}\nis_sorted 1\n"
    );
    for bucket in 0..65536 {
        if let Some(&count) = records.get(&bucket) {
            writeln!(expected, "{bucket} 0 {} {count}", offsets[&bucket]).unwrap();
        } else {
            writeln!(expected, "{bucket} -1 0 0").unwrap();
        }
    }
    expected
}

fn expected_counting(nonzero: &[(usize, usize)]) -> String {
    let counts = nonzero.iter().copied().collect::<BTreeMap<_, _>>();
    let mut expected = String::new();
    for multiplicity in 1..=MAX_MULTIPLICITY as usize {
        writeln!(
            expected,
            "{multiplicity} {}",
            counts.get(&multiplicity).copied().unwrap_or(0)
        )
        .unwrap();
    }
    expected
}

#[allow(clippy::too_many_arguments)]
fn assert_count_fixture(
    name: &str,
    reads: &[Vec<u8>],
    k: usize,
    minimum: usize,
    words_per_edge: usize,
    edges_hex: &str,
    candidates_hex: &str,
    nonzero: &[(usize, usize)],
    candidate_reads: usize,
    reads_with_tips: usize,
) {
    let temp = TempDir::new();
    let fasta = temp.path(&format!("{name}.fa"));
    let mut input = Vec::new();
    for (index, read) in reads.iter().enumerate() {
        writeln!(input, ">read{index}").unwrap();
        input.extend_from_slice(read);
        input.push(b'\n');
    }
    fs::write(&fasta, input).unwrap();
    let config = temp.path(&format!("{name}.lib"));
    fs::write(&config, format!("{name}\nse {}\n", fasta.display())).unwrap();
    let library = temp.path(&format!("{name}-library"));
    SequenceLibCollection::build(&config, &library).unwrap();
    let output_prefix = temp.path(&format!("{name}-output"));
    let output = Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg("count")
        .args(["-k", &k.to_string(), "-m", &minimum.to_string()])
        .args(["--host_mem", "1000000000", "--num_cpu_threads", "1"])
        .arg("--read_lib_file")
        .arg(&library)
        .arg("--output_prefix")
        .arg(&output_prefix)
        .args(["--mem_flag", "2"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}: {output:?}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    let edge_bytes = hex_bytes(edges_hex);
    assert_eq!(
        fs::read(suffixed(&output_prefix, ".edges.0")).unwrap(),
        edge_bytes
    );
    assert_eq!(
        fs::read(suffixed(&output_prefix, ".cand")).unwrap(),
        hex_bytes(candidates_hex)
    );
    assert_eq!(
        fs::read_to_string(suffixed(&output_prefix, ".edges.info")).unwrap(),
        expected_edges_info(k, words_per_edge, &edge_bytes)
    );
    assert_eq!(
        fs::read_to_string(suffixed(&output_prefix, ".counting")).unwrap(),
        expected_counting(nonzero)
    );
    assert_eq!(
        String::from_utf8(output.stderr).unwrap(),
        format!(
            "Total number of candidate reads: {candidate_reads} ({reads_with_tips})\nTotal number of solid edges: {}\n",
            edge_bytes.len() / (words_per_edge * 4)
        )
    );
}

fn fasta_records(path: &str) -> Vec<Vec<u8>> {
    parse_fastx(&fs::read(path).unwrap())
        .unwrap()
        .into_iter()
        .map(|record| record.sequence)
        .collect()
}

#[test]
fn count_differential_offsets_are_bounded_and_deterministic() {
    let temp = TempDir::new();
    let fasta = temp.path("differential.fa");
    fs::write(
        &fasta,
        b">r0\nAACCGGTTACGTAACCGGTT\n>r1\nAACCGGTTACGTAACCGGTT\n",
    )
    .unwrap();
    let config = temp.path("differential.lib");
    fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
    let library = temp.path("differential-library");
    SequenceLibCollection::build(&config, &library).unwrap();
    let first = temp.path("differential-first");
    let second = temp.path("differential-second");
    let make_options = |output_prefix| KmerCounterOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: 64.0,
        n_threads: 4,
        read_lib_file: library.clone(),
        output_prefix,
        mem_flag: 0,
    };
    let first_stats = count(&make_options(first.clone())).unwrap();
    let second_stats = count(&make_options(second.clone())).unwrap();
    assert!(first_stats.lv1_iterations > 1);
    assert!(first_stats.differential_offsets > 0);
    assert_eq!(first_stats.temp_files_remaining, 0);
    assert_eq!(first_stats, second_stats);
    for suffix in [
        ".edges.0",
        ".edges.1",
        ".edges.2",
        ".edges.3",
        ".edges.info",
        ".cand",
        ".counting",
    ] {
        assert_eq!(
            fs::read(suffixed(&first, suffix)).unwrap(),
            fs::read(suffixed(&second, suffix)).unwrap(),
            "{suffix}"
        );
    }
}

#[test]
fn count_matches_cpp_normal_and_empty_fixtures() {
    let first = fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r3_1.fa"));
    let second = fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r3_2.fa"));
    let mut reads = Vec::new();
    for index in 0..4 {
        reads.push(first[index].clone());
        reads.push(second[index].clone());
    }
    assert_count_fixture(
        "normal",
        &reads,
        21,
        2,
        2,
        NORMAL_EDGES,
        NORMAL_CANDIDATES,
        &[(1, 540), (2, 25), (3, 14)],
        2,
        2,
    );
    assert_count_fixture("empty", &[], 21, 2, 2, "", "", &[], 0, 0);
}

#[test]
fn count_matches_cpp_large_and_saturated_multiplicities() {
    let source =
        fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r4.fa"))[0][..32].to_vec();
    let large = (0..300).map(|_| source.clone()).collect::<Vec<_>>();
    assert_count_fixture(
        "large",
        &large,
        7,
        2,
        1,
        LARGE_EDGES,
        "",
        &[(300, 25)],
        0,
        300,
    );
    let saturation = (0..65536).map(|_| b"AACG".to_vec()).collect::<Vec<_>>();
    assert_count_fixture(
        "saturation",
        &saturation,
        3,
        2,
        1,
        "ffff0090",
        "",
        &[(65535, 1)],
        0,
        65536,
    );
}

#[test]
fn count_matches_cpp_u64_boundary_k31() {
    let source =
        fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r4.fa"))[0][..48].to_vec();
    assert_count_fixture(
        "k31",
        &[source.clone(), source],
        31,
        2,
        3,
        K31_EDGES,
        "",
        &[(2, 17)],
        0,
        2,
    );
}

#[test]
fn count_matches_cpp_k255_fixture() {
    let source = fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/loop.fa"))[0]
        [..300]
        .to_vec();
    assert_count_fixture(
        "k255",
        &[source],
        255,
        1,
        17,
        K255_EDGES,
        "",
        &[(1, 45)],
        0,
        1,
    );
}

fn expanded_positions(values: &[u8], c: u8) -> Vec<u64> {
    values
        .iter()
        .enumerate()
        .filter(|&(_, &value)| value == c)
        .map(|(index, _)| index as u64)
        .collect()
}

fn expanded_rank(positions: &[u64], position: i64) -> i64 {
    if position < 0 {
        return 0;
    }
    positions.partition_point(|&value| value <= position as u64) as i64
}

fn expanded_select(positions: &[u64], ranking: i64) -> u64 {
    if ranking < 0 {
        return u64::MAX;
    }
    positions.get(ranking as usize).copied().unwrap_or(u64::MAX)
}

fn check_packed_rns<const BASE: usize, const ALPHABET: usize>(values: &[u8]) {
    let bases_per_word = 64 / BASE;
    let mut words = vec![0_u64; values.len().div_ceil(bases_per_word)];
    for (index, &value) in values.iter().enumerate() {
        words[index / bases_per_word] |= u64::from(value) << (index % bases_per_word * BASE);
    }
    let packed = PackedRankSelect::<BASE, ALPHABET>::new(words, values.len());
    let small = values.len() <= 2048;
    for c in 0..ALPHABET as u8 {
        let positions = expanded_positions(values, c);
        let mut rank_positions = (0..=values.len() + 1).collect::<Vec<_>>();
        if !small {
            rank_positions = (0..=values.len()).step_by(97).collect();
            rank_positions.extend([
                0,
                1,
                63,
                64,
                65,
                1023,
                1024,
                1025,
                65535,
                65536,
                65537,
                values.len(),
            ]);
        }
        for position in rank_positions {
            assert_eq!(
                packed.rank(c, position as i64),
                expanded_rank(&positions, position as i64),
                "base={BASE} c={c} position={position}"
            );
        }
        assert_eq!(packed.rank(c, -1), 0);
        assert_eq!(packed.rank(c, -2), 0);
        let mut rankings = (0..=positions.len() + 1).collect::<Vec<_>>();
        if !small {
            rankings = (0..=positions.len()).step_by(101).collect();
            rankings.extend([
                0,
                1,
                positions.len().saturating_sub(1),
                positions.len(),
                positions.len() + 1,
            ]);
        }
        for ranking in rankings {
            assert_eq!(
                packed.select(c, ranking as i64),
                expanded_select(&positions, ranking as i64),
                "base={BASE} c={c} ranking={ranking}"
            );
        }
        assert_eq!(packed.select(c, -1), u64::MAX);
        assert_eq!(packed.select(c, -2), u64::MAX);
    }
}

#[test]
fn packed_rns_boundaries_match_expanded_oracle() {
    for len in [0, 1, 2, 63, 64, 65, 1023, 1024, 1025, 65535, 65536, 65537] {
        let bits = (0..len)
            .map(|index| (index % 3 == 0) as u8)
            .collect::<Vec<_>>();
        check_packed_rns::<1, 2>(&bits);
        let w = (0..len).map(|index| (index % 9) as u8).collect::<Vec<_>>();
        check_packed_rns::<4, 9>(&w);
    }
}

#[test]
fn packed_rns_random_inputs_match_expanded_oracle() {
    let mut state = 0x4d59_5df4_d0f3_3173_u64;
    for len in [7, 61, 65, 511, 1025, 4097, 65537, 70001] {
        let bits = (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state & 1) as u8
            })
            .collect::<Vec<_>>();
        check_packed_rns::<1, 2>(&bits);
        let w = (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state % 9) as u8
            })
            .collect::<Vec<_>>();
        check_packed_rns::<4, 9>(&w);
    }
}

#[test]
fn packed_rns_unaligned_tail_matches_expanded_oracle() {
    for len in [1031, 1089, 1500, 2047] {
        let bits = (0..len)
            .map(|index| (index % 3 == 0) as u8)
            .collect::<Vec<_>>();
        check_packed_rns::<1, 2>(&bits);
        let w = (0..len).map(|index| (index % 9) as u8).collect::<Vec<_>>();
        check_packed_rns::<4, 9>(&w);
    }
}

#[test]
fn forward_lookup_all_w_and_last_selection_match_packed_oracles() {
    let items = [
        SdbgItem::new(1, 1, 0, 1),
        SdbgItem::new(0, 0, 0, 1),
        SdbgItem::new(1, 0, 0, 1),
        SdbgItem::new(8, 1, 0, 1),
        SdbgItem::new(2, 1, 0, 1),
        SdbgItem::new(1, 1, 0, 1),
        SdbgItem::new(8, 0, 0, 1),
        SdbgItem::new(0, 1, 0, 1),
        SdbgItem::new(2, 0, 0, 1),
        SdbgItem::new(3, 0, 0, 1),
        SdbgItem::new(4, 0, 0, 1),
        SdbgItem::new(5, 0, 0, 1),
        SdbgItem::new(6, 0, 0, 1),
        SdbgItem::new(7, 0, 0, 1),
        SdbgItem::new(0, 0, 0, 1),
        SdbgItem::new(1, 0, 0, 1),
        SdbgItem::new(2, 0, 0, 1),
        SdbgItem::new(3, 0, 0, 1),
        SdbgItem::new(4, 0, 0, 1),
        SdbgItem::new(5, 0, 0, 1),
        SdbgItem::new(6, 0, 0, 1),
        SdbgItem::new(7, 0, 0, 1),
        SdbgItem::new(8, 0, 0, 1),
    ];
    let lookup = ForwardLookup::new(&items).unwrap();
    let mut w_words = vec![0_u64; items.len().div_ceil(16)];
    for (index, item) in items.iter().enumerate() {
        w_words[index / 16] |= u64::from(item.w) << (index % 16 * 4);
    }
    let packed_w = PackedRankSelect::<4, 9>::new(w_words, items.len());
    for (index, item) in items.iter().enumerate() {
        assert_eq!(
            i64::from(lookup.rank_w(index)),
            packed_w.rank(item.w, index as i64),
            "position {index}, symbol {}",
            item.w
        );
    }
    let last_words = [0b1011_1001_u64];
    let packed_last = PackedRankSelect::<1, 2>::new(last_words.to_vec(), items.len());
    for ranking in [-1, 0, 1, 2, 3, 4, 5, 99] {
        assert_eq!(lookup.select_last(ranking), packed_last.select(1, ranking));
    }
    assert!(lookup.allocated_bytes() >= items.len() * size_of::<u32>());

    for w in 0..=8 {
        let item = SdbgItem::new(w, 1, 0, 1);
        let lookup = ForwardLookup::new(&[item]).unwrap();
        assert_eq!(lookup.rank_w(0), 1);
        assert_eq!(lookup.select_last(0), 0);
        assert_eq!(lookup.select_last(1), u64::MAX);
        assert!(lookup.allocated_bytes() >= 2 * size_of::<u32>());
    }
}

#[test]
fn forward_lookup_empty_and_partial_inputs_have_safe_bounds() {
    let empty = ForwardLookup::new(&[]).unwrap();
    assert_eq!(empty.allocated_bytes(), 0);
    for ranking in [-1, 0, 1, i64::MAX] {
        assert_eq!(empty.select_last(ranking), u64::MAX);
    }
    let no_last = ForwardLookup::new(&[SdbgItem::new(7, 0, 0, 1)]).unwrap();
    assert_eq!(no_last.rank_w(0), 1);
    for ranking in [-1, 0, 1] {
        assert_eq!(no_last.select_last(ranking), u64::MAX);
    }
    assert!(Sdbg::supports_u32_edge_index(0));
    assert!(Sdbg::supports_u32_edge_index(u32::MAX as u64 - 2));
    assert!(!Sdbg::supports_u32_edge_index(u32::MAX as u64 - 1));
    assert!(!Sdbg::supports_u32_edge_index(u32::MAX as u64));
}

#[test]
fn forward_lookup_short_k_and_k255_navigation_matches_existing_oracles() {
    packed_sdbg_navigation_boundaries();
}

#[test]
fn u32_edge_index_boundaries() {
    assert!(Sdbg::supports_u32_edge_index(0));
    assert!(Sdbg::supports_u32_edge_index(u32::MAX as u64 - 2));
    assert!(!Sdbg::supports_u32_edge_index(u32::MAX as u64 - 1));
    assert!(!Sdbg::supports_u32_edge_index(u32::MAX as u64));
}

#[test]
fn packed_sdbg_navigation_boundaries() {
    let mut state = 0x4d59_5df4_d0f3_3173_u64;
    let read = (0..300)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state >> 62) as usize]
        })
        .collect::<Vec<_>>();
    for k in [1, 3, 5, 7, 21, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255] {
        let temp = TempDir::new();
        let prefix = temp.path("graph");
        if let Some((left_bucket, right_bucket, data)) = match k {
            1 => Some((16384, 32768, "12011301")),
            3 => Some((0, 64512, "11011401")),
            5 => Some((21824, 43648, "12011301")),
            7 => Some((21844, 43688, "12011301")),
            _ => None,
        } {
            let records = format!("{left_bucket} 0 0 1 0 0\n{right_bucket} 0 2 1 0 0");
            write_sdbg(&prefix, k, &records, data);
        } else {
            let library = temp.path("library");
            let fasta = temp.path("reads.fa");
            let config = temp.path("reads.lib");
            let mut input = Vec::new();
            for index in 0..4 {
                writeln!(input, ">read{index}").unwrap();
                input.extend_from_slice(&read);
                input.push(b'\n');
            }
            fs::write(&fasta, input).unwrap();
            fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
            SequenceLibCollection::build(&config, &library).unwrap();
            run_read2sdbg(&Read2SdbgOptions {
                k,
                solid_threshold: 1,
                host_mem: 1_000_000_000.0,
                n_threads: 1,
                read_lib_file: library,
                output_prefix: prefix.clone(),
                mem_flag: 1,
                need_mercy: false,
            })
            .unwrap();
        }
        let graph = Sdbg::load_from_file(&prefix).unwrap();
        for edge in 0..graph.size() {
            if !graph.is_valid_edge(edge) {
                continue;
            }
            assert_eq!(graph.get_label(edge).len(), k);
            if let Some(next) = graph.next_simple_path_edge(edge) {
                assert_eq!(graph.prev_simple_path_edge(next), Some(edge));
            }
            if let Some(previous) = graph.prev_simple_path_edge(edge) {
                assert_eq!(graph.next_simple_path_edge(previous), Some(edge));
            }
            if let Some(reverse) = graph.reverse_complement(edge) {
                assert_eq!(graph.reverse_complement(reverse), Some(edge));
            }
        }
    }
}
