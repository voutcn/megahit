use megahit::Kmer;
use megahit::iterate::{IterateOptions, run as run_iteration};
use megahit::kmsort::kmsort;
use megahit::read_lib::SequenceLibCollection;
use megahit::read_to_sdbg::{Read2SdbgOptions, count_read_buckets, run as run_read};
use megahit::sdbg::MAX_MULTIPLICITY;
use megahit::seq_to_sdbg::{Seq2SdbgOptions, count_sequence_buckets, run as run_seq};
use megahit::sequence::parse_fastx;
use std::alloc::{GlobalAlloc, Layout, System};
use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

struct CountingAllocator;

static CURRENT_ALLOCATED: AtomicUsize = AtomicUsize::new(0);
static PEAK_ALLOCATED: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let pointer = unsafe { System.alloc(layout) };
        if !pointer.is_null() {
            let current =
                CURRENT_ALLOCATED.fetch_add(layout.size(), Ordering::Relaxed) + layout.size();
            PEAK_ALLOCATED.fetch_max(current, Ordering::Relaxed);
        }
        pointer
    }

    unsafe fn dealloc(&self, pointer: *mut u8, layout: Layout) {
        unsafe { System.dealloc(pointer, layout) };
        CURRENT_ALLOCATED.fetch_sub(layout.size(), Ordering::Relaxed);
    }
}

#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;

const READ_GRAPH_RECORDS: &str = "64080 0 0 2 1 0\n59715 0 8 1 0 0\n58618 0 10 1 0 0\n42254 0 12 1 0 0\n37945 0 14 1 0 0\n37865 0 16 1 0 0\n20708 0 18 1 0 0\n20389 0 20 1 0 0\n17299 0 22 1 0 0\n16020 0 24 1 0 0\n14654 0 26 1 0 0\n3663 0 28 1 0 0\n";

const READ_GRAPH_DATA: &str = "2104000050fa100414041104140413041404130413041204120411041202";

const READ_MERCY_RECORDS: &str = "65530 0 0 2 0 0\n65515 0 4 2 0 0\n65486 0 8 2 0 0\n65452 0 12 2 0 0\n65337 0 16 2 0 0\n65200 0 20 2 0 0\n64740 0 24 2 0 0\n64195 0 28 2 0 0\n62352 0 32 2 0 0\n62153 0 36 1 1 0\n61760 0 46 1 0 0\n60321 0 48 1 0 0\n60173 0 50 2 0 0\n59473 0 54 1 0 0\n58405 0 56 2 0 0\n55659 0 60 2 0 0\n52802 0 64 2 0 0\n50951 0 68 1 0 0\n50847 0 70 1 0 0\n50432 0 72 1 0 0\n50021 0 74 2 0 0\n49663 0 78 1 0 0\n49139 0 80 1 0 0\n48306 0 82 1 0 0\n47636 0 84 1 0 0\n45273 0 86 2 0 0\n44850 0 90 2 0 0\n44677 0 94 1 0 0\n44086 0 96 2 0 0\n42556 0 100 1 0 0\n41285 0 102 1 0 0\n40048 0 104 1 0 0\n40041 0 106 1 0 0\n39153 0 108 1 0 0\n38655 0 110 1 0 0\n38601 0 112 2 0 0\n37014 0 116 2 0 0\n36628 0 120 1 0 0\n34214 0 122 2 0 0\n34070 0 126 1 0 0\n32766 0 128 1 0 0\n29445 0 130 2 0 0\n29121 0 134 1 0 0\n29095 0 136 1 0 0\n28799 0 138 1 0 0\n28668 0 140 1 0 0\n27023 0 142 1 0 0\n26396 0 144 1 0 0\n26394 0 146 2 0 0\n26029 0 150 2 0 0\n25541 0 154 1 0 0\n24822 0 156 2 0 0\n23551 0 160 1 0 0\n23334 0 162 2 0 0\n23139 0 166 1 0 0\n22983 0 168 1 0 0\n20839 0 170 1 0 0\n20480 0 172 1 0 0\n17820 0 174 1 0 0\n16987 0 176 2 0 0\n16386 0 180 1 0 0\n15440 0 182 1 0 0\n14601 0 184 2 0 0\n13914 0 188 2 0 0\n12076 0 192 1 0 0\n9650 0 194 2 0 0\n8191 0 198 1 0 0\n7199 0 200 1 0 0\n6782 0 202 1 1 0\n5784 0 212 1 0 0\n5745 0 214 1 0 0\n5209 0 216 1 0 0\n5120 0 218 1 0 0\n3478 0 220 2 0 0\n3019 0 224 1 0 0\n2412 0 226 2 0 0\n2047 0 230 1 0 0\n754 0 232 1 0 0\n188 0 234 1 0 0\n47 0 236 1 0 0\n11 0 238 1 0 0\n63921 0 240 1 0 0\n63178 0 242 1 0 0\n63164 0 244 1 0 0\n62253 0 246 1 0 0\n62241 0 248 1 0 0\n60147 0 250 1 0 0\n59078 0 252 1 0 0\n56513 0 254 1 0 0\n56104 0 256 1 0 0\n56089 0 258 1 0 0\n56051 0 260 1 0 0\n55750 0 262 1 0 0\n55064 0 264 1 0 0\n52406 0 266 1 0 0\n52358 0 268 1 0 0\n52246 0 270 1 0 0\n52245 0 272 1 0 0\n52071 0 274 1 0 0\n51734 0 276 1 0 0\n51639 0 278 1 0 0\n51591 0 280 1 0 0\n51303 0 282 1 0 0\n50755 0 284 1 0 0\n50710 0 286 1 0 0\n50703 0 288 1 0 0\n49504 0 290 1 0 0\n49491 0 292 1 0 0\n48331 0 294 1 0 0\n48328 0 296 1 0 0\n46896 0 298 1 0 0\n46790 0 300 1 0 0\n46705 0 302 1 0 0\n46534 0 304 1 0 0\n45701 0 306 1 0 0\n45677 0 308 1 0 0\n45665 0 310 1 0 0\n45456 0 312 1 0 0\n45445 0 314 1 0 0\n44465 0 316 1 0 0\n44401 0 318 1 0 0\n43980 0 320 1 0 0\n41321 0 322 1 0 0\n39795 0 324 1 0 0\n39704 0 326 1 0 0\n39027 0 328 1 0 0\n38582 0 330 1 0 0\n38581 0 332 1 0 0\n37098 0 334 1 0 0\n34608 0 336 1 0 0\n34417 0 338 1 0 0\n33755 0 340 1 0 0\n33754 0 342 1 0 0\n29059 0 344 1 0 0\n28108 0 346 1 0 0\n27809 0 348 1 0 0\n27803 0 350 1 0 0\n27800 0 352 1 0 0\n27748 0 354 1 0 0\n27745 0 356 1 0 0\n27596 0 358 1 0 0\n27500 0 360 1 0 0\n27484 0 362 1 0 0\n25658 0 364 1 0 0\n25036 0 366 1 0 0\n24937 0 368 1 0 0\n23648 0 370 1 0 0\n23259 0 372 1 0 0\n23255 0 374 1 0 0\n22589 0 376 1 0 0\n21753 0 378 1 0 0\n21478 0 380 1 0 0\n20379 0 382 1 0 0\n17323 0 384 1 0 0\n15980 0 386 1 0 0\n15794 0 388 1 0 0\n15791 0 390 1 0 0\n15036 0 392 1 0 0\n13017 0 394 1 0 0\n12825 0 396 1 0 0\n12376 0 398 1 0 0\n12372 0 400 1 0 0\n11676 0 402 1 0 0\n10330 0 404 1 0 0\n9948 0 406 1 0 0\n9756 0 408 1 0 0\n8604 0 410 1 0 0\n7361 0 412 1 0 0\n6598 0 414 1 0 0\n6414 0 416 1 0 0\n6234 0 418 1 0 0\n6205 0 420 1 0 0\n5647 0 422 1 0 0\n5438 0 424 1 0 0\n3948 0 426 1 0 0\n3947 0 428 1 0 0\n3759 0 430 1 0 0\n1411 0 432 1 0 0\n1359 0 434 1 0 0\n";

const READ_MERCY_DATA: &str = "1201160114011401130117011401140114011401140114011401140114011401140114012302b5aec9f2020000141102100214011401130211011101110111011401140112021202140213011301120212021102130213011301130112011402140114011202140212021202130210021101110114011401120202011301130211021401110113021302110212021202120201011401140114011302110112011302130113011102110211021102120213011301120213021401140111011101110211011101110214022402004c7e1a030000691302120213021402140114011102120112011402110211021102120211011101110113011301110114011301140113011401130113011401140112011201110113011301130111011301130112011101110113011301120113011101130112011201120112011201120112011401110111011401110112011201120112011101120112011201130114011201120114011301140112011201110113011101140113011301110111011201120113011201110111011101140114011401140114011401140114011401130113011401140114011101110113011301120114011401";

const READ_K255_RECORDS: &str = "64324 0 0 1 0 0\n62583 0 2 1 0 0\n62119 0 4 1 0 0\n61543 0 6 1 1 0\n60691 0 72 1 0 0\n59679 0 74 1 0 0\n59242 0 76 1 0 0\n59073 0 78 1 0 0\n58466 0 80 1 0 0\n58177 0 82 1 0 0\n56950 0 84 1 0 0\n56902 0 86 1 0 0\n56553 0 88 1 0 0\n55965 0 90 1 0 0\n54516 0 92 1 0 0\n54253 0 94 1 0 0\n53724 0 96 1 0 0\n53555 0 98 1 0 0\n53364 0 100 1 0 0\n52881 0 102 1 0 0\n52844 0 104 1 0 0\n52711 0 106 1 0 0\n51868 0 108 1 0 0\n50122 0 110 1 0 0\n49566 0 112 1 0 0\n49441 0 114 1 0 0\n46156 0 116 1 0 0\n45298 0 118 1 0 0\n45128 0 120 1 0 0\n43476 0 122 1 0 0\n43457 0 124 1 0 0\n42835 0 126 1 0 0\n42758 0 128 1 0 0\n42108 0 130 1 0 0\n40500 0 132 1 0 0\n40361 0 134 1 0 0\n40271 0 136 1 0 0\n39961 0 138 1 0 0\n39684 0 140 1 0 0\n37360 0 142 1 0 0\n37256 0 144 1 0 0\n36103 0 146 1 0 0\n36062 0 148 1 0 0\n34915 0 150 1 0 0\n34355 0 152 1 0 0\n31769 0 154 1 0 0\n31194 0 156 1 0 0\n31000 0 158 1 0 0\n30928 0 160 1 0 0\n30522 0 162 1 0 0\n30375 0 164 1 0 0\n30013 0 166 1 0 0\n29947 0 168 1 0 0\n29604 0 170 1 0 0\n28775 0 172 1 0 0\n27666 0 174 1 0 0\n27253 0 176 1 0 0\n26509 0 178 1 0 0\n25399 0 180 1 0 0\n25112 0 182 1 0 0\n21457 0 184 1 0 0\n20404 0 186 1 0 0\n20295 0 188 1 0 0\n19686 0 190 1 0 0\n18551 0 192 1 1 0\n18369 0 258 1 0 0\n18291 0 260 1 0 0\n17953 0 262 1 0 0\n17614 0 264 1 0 0\n16851 0 266 1 0 0\n16081 0 268 1 0 0\n15645 0 270 1 0 0\n15529 0 272 1 0 0\n14919 0 274 1 0 0\n14768 0 276 1 0 0\n14237 0 278 1 0 0\n13341 0 280 1 0 0\n13211 0 282 1 0 0\n13177 0 284 1 0 0\n11324 0 286 1 0 0\n10864 0 288 1 0 0\n8588 0 290 1 0 0\n7942 0 292 1 0 0\n7630 0 294 1 0 0\n7486 0 296 1 0 0\n6627 0 298 1 0 0\n6349 0 300 1 0 0\n6278 0 302 1 0 0\n4921 0 304 1 0 0\n4637 0 306 1 0 0\n3882 0 308 1 0 0\n1871 0 310 1 0 0\n1656 0 312 1 0 0\n1159 0 314 1 0 0\n";

const READ_K255_DATA: &str = "1101110111012201644467f0c5de351d8dcce328461d08b5d7b243666d94abda7a29915777e478bc596d2fab7a1b7aab13569cff4b991af1de2290db843b93f19b34be38703c5cc9140111011201110112011201110110011201120112011201140113011101120111011101140113011201130114011101120112011101130113011401120114011301130114011301140114011201120111011101140114011301110113011301110114011301130114011101110111011401140112011101210118f97748b05b991e00c96a3b15521b521507869ac1d2e4222ab997525815e986663e7128a1df8b6ed734cc8d8ba348acf026eee6838b4cb98c2456a280e476db13011401130114011401120112011101140114011401130112011301100114011301120112011101110113011201120111011401120114011401";

const SEQ_MERCY_RECORDS: &str = "65515 0 0 2 0 0\n65452 0 4 2 0 0\n65337 0 8 2 0 0\n65200 0 12 2 0 0\n64740 0 16 2 0 0\n64195 0 20 2 0 0\n62352 0 24 2 0 0\n60173 0 28 2 0 0\n58405 0 32 2 0 0\n55659 0 36 2 0 0\n52802 0 40 2 0 0\n50021 0 44 2 0 0\n45273 0 48 2 0 0\n44850 0 52 2 0 0\n44086 0 56 2 0 0\n38601 0 60 2 0 0\n37014 0 64 2 0 0\n29445 0 68 2 0 0\n26029 0 72 2 0 0\n24822 0 76 2 0 0\n23334 0 80 2 0 0\n16987 0 84 2 0 0\n14601 0 88 2 0 0\n13914 0 92 2 0 0\n9650 0 96 2 0 0\n3478 0 100 2 0 0\n2412 0 104 2 0 0\n65530 0 108 2 0 0\n65486 0 112 2 0 0\n34214 0 116 2 0 0\n26394 0 120 2 0 0\n49139 0 124 1 0 0\n40041 0 126 1 0 0\n32766 0 128 1 0 0\n5784 0 130 1 0 0\n63921 0 132 1 0 0\n63178 0 134 1 0 0\n63164 0 136 1 0 0\n62253 0 138 1 0 0\n62241 0 140 1 0 0\n61760 0 142 1 0 0\n60147 0 144 1 0 0\n59473 0 146 1 0 0\n59078 0 148 1 0 0\n56513 0 150 1 0 0\n56104 0 152 1 0 0\n56089 0 154 1 0 0\n56051 0 156 1 0 0\n55750 0 158 1 0 0\n55064 0 160 1 0 0\n52406 0 162 1 0 0\n52358 0 164 1 0 0\n52246 0 166 1 0 0\n52245 0 168 1 0 0\n52071 0 170 1 0 0\n51734 0 172 1 0 0\n51639 0 174 1 0 0\n51591 0 176 1 0 0\n51303 0 178 1 0 0\n50951 0 180 1 0 0\n50755 0 182 1 0 0\n50710 0 184 1 0 0\n50703 0 186 1 0 0\n50432 0 188 1 0 0\n49663 0 190 1 0 0\n49504 0 192 1 0 0\n49491 0 194 1 0 0\n48331 0 196 1 0 0\n48328 0 198 1 0 0\n47636 0 200 1 0 0\n46896 0 202 1 0 0\n46790 0 204 1 0 0\n46705 0 206 1 0 0\n46534 0 208 1 0 0\n45701 0 210 1 0 0\n45677 0 212 1 0 0\n45665 0 214 1 0 0\n45456 0 216 1 0 0\n45445 0 218 1 0 0\n44465 0 220 1 0 0\n44401 0 222 1 0 0\n43980 0 224 1 0 0\n42556 0 226 1 0 0\n41321 0 228 1 0 0\n41285 0 230 1 0 0\n40048 0 232 1 0 0\n39795 0 234 1 0 0\n39704 0 236 1 0 0\n39153 0 238 1 0 0\n39027 0 240 1 0 0\n38582 0 242 1 0 0\n38581 0 244 1 0 0\n37098 0 246 1 0 0\n36628 0 248 1 0 0\n34608 0 250 1 0 0\n34417 0 252 1 0 0\n34070 0 254 1 0 0\n33755 0 256 1 0 0\n33754 0 258 1 0 0\n29121 0 260 1 0 0\n29095 0 262 1 0 0\n29059 0 264 1 0 0\n28799 0 266 1 0 0\n28668 0 268 1 0 0\n28108 0 270 1 0 0\n27809 0 272 1 0 0\n27803 0 274 1 0 0\n27800 0 276 1 0 0\n27748 0 278 1 0 0\n27745 0 280 1 0 0\n27596 0 282 1 0 0\n27500 0 284 1 0 0\n27484 0 286 1 0 0\n27023 0 288 1 0 0\n26396 0 290 1 0 0\n25658 0 292 1 0 0\n25541 0 294 1 0 0\n25036 0 296 1 0 0\n24937 0 298 1 0 0\n23648 0 300 1 0 0\n23259 0 302 1 0 0\n23255 0 304 1 0 0\n23139 0 306 1 0 0\n22983 0 308 1 0 0\n22589 0 310 1 0 0\n21753 0 312 1 0 0\n21478 0 314 1 0 0\n20839 0 316 1 0 0\n20480 0 318 1 0 0\n20379 0 320 1 0 0\n17820 0 322 1 0 0\n17323 0 324 1 0 0\n16386 0 326 1 0 0\n15980 0 328 1 0 0\n15794 0 330 1 0 0\n15791 0 332 1 0 0\n15440 0 334 1 0 0\n15036 0 336 1 0 0\n13017 0 338 1 0 0\n12825 0 340 1 0 0\n12376 0 342 1 0 0\n12372 0 344 1 0 0\n12076 0 346 1 0 0\n11676 0 348 1 0 0\n10330 0 350 1 0 0\n9948 0 352 1 0 0\n9756 0 354 1 0 0\n8604 0 356 1 0 0\n8191 0 358 1 0 0\n7361 0 360 1 0 0\n7199 0 362 1 0 0\n6598 0 364 1 0 0\n6414 0 366 1 0 0\n6234 0 368 1 0 0\n6205 0 370 1 0 0\n5745 0 372 1 0 0\n5647 0 374 1 0 0\n5438 0 376 1 0 0\n5209 0 378 1 0 0\n5120 0 380 1 0 0\n3948 0 382 1 0 0\n3947 0 384 1 0 0\n3759 0 386 1 0 0\n3019 0 388 1 0 0\n2047 0 390 1 0 0\n1411 0 392 1 0 0\n1359 0 394 1 0 0\n754 0 396 1 0 0\n188 0 398 1 0 0\n47 0 400 1 0 0\n11 0 402 1 0 0\n50847 0 404 1 0 0\n48306 0 406 1 0 0\n44677 0 408 1 0 0\n23551 0 410 1 0 0\n62153 0 412 1 1 0\n60321 0 422 1 0 0\n38655 0 424 1 0 0\n6782 0 426 1 1 0\n";

const SEQ_MERCY_DATA: &str = "140114011401140114011401140114011401140114011401140114011401140111011101110111011401140113011301130113011301120114011401110111011401140114011101140114011101120113011301130113011401140111011101110111011401140112011201120116011301170102011301010114011202120211021302110111011101130113011102110113021401130114011301140113011301140114011201120111011301130113011101120213011301120114021202110111011301130113021201130111011301120112011201120112011201120114011202110114021202110114011302110112011201120112021201110113021201120113021302120111021202130114011201120114011301140112011201120212021101130213011101140113011301110211021101110112011102110212011202130112021201110111011302110114011401140114011102140114011401140114011102130114021301140114011401120211011101130214021301130112011102140214011401110211021102120212021102140213022300b5aec9f2ffff0214100010002400004c7e1affff0369";

const SEQ_K255_RECORDS: &str = "64324 0 0 1 0 0\n62583 0 2 1 0 0\n62119 0 4 1 0 0\n61543 0 6 1 1 0\n60691 0 72 1 0 0\n59679 0 74 1 0 0\n59242 0 76 1 0 0\n59073 0 78 1 0 0\n58466 0 80 1 0 0\n58177 0 82 1 0 0\n56950 0 84 1 0 0\n56902 0 86 1 0 0\n56553 0 88 1 0 0\n55965 0 90 1 0 0\n54516 0 92 1 0 0\n54253 0 94 1 0 0\n53724 0 96 1 0 0\n53555 0 98 1 0 0\n53364 0 100 1 0 0\n52881 0 102 1 0 0\n52844 0 104 1 0 0\n52711 0 106 1 0 0\n51868 0 108 1 0 0\n50122 0 110 1 0 0\n49566 0 112 1 0 0\n49441 0 114 1 0 0\n46156 0 116 1 0 0\n45298 0 118 1 0 0\n45128 0 120 1 0 0\n43476 0 122 1 0 0\n43457 0 124 1 0 0\n42835 0 126 1 0 0\n42758 0 128 1 0 0\n42108 0 130 1 0 0\n40500 0 132 1 0 0\n40361 0 134 1 0 0\n40271 0 136 1 0 0\n39961 0 138 1 0 0\n39684 0 140 1 0 0\n37360 0 142 1 0 0\n37256 0 144 1 0 0\n36103 0 146 1 0 0\n36062 0 148 1 0 0\n34915 0 150 1 0 0\n34355 0 152 1 0 0\n31769 0 154 1 0 0\n31194 0 156 1 0 0\n31000 0 158 1 0 0\n30928 0 160 1 0 0\n30522 0 162 1 0 0\n30375 0 164 1 0 0\n30013 0 166 1 0 0\n29947 0 168 1 0 0\n29604 0 170 1 0 0\n28775 0 172 1 0 0\n27666 0 174 1 0 0\n27253 0 176 1 0 0\n26509 0 178 1 0 0\n25399 0 180 1 0 0\n25112 0 182 1 0 0\n21457 0 184 1 0 0\n20404 0 186 1 0 0\n20295 0 188 1 0 0\n19686 0 190 1 0 0\n18551 0 192 1 1 0\n18369 0 258 1 0 0\n18291 0 260 1 0 0\n17953 0 262 1 0 0\n17614 0 264 1 0 0\n16851 0 266 1 0 0\n16081 0 268 1 0 0\n15645 0 270 1 0 0\n15529 0 272 1 0 0\n14919 0 274 1 0 0\n14768 0 276 1 0 0\n14237 0 278 1 0 0\n13341 0 280 1 0 0\n13211 0 282 1 0 0\n13177 0 284 1 0 0\n11324 0 286 1 0 0\n10864 0 288 1 0 0\n8588 0 290 1 0 0\n7942 0 292 1 0 0\n7630 0 294 1 0 0\n7486 0 296 1 0 0\n6627 0 298 1 0 0\n6349 0 300 1 0 0\n6278 0 302 1 0 0\n4921 0 304 1 0 0\n4637 0 306 1 0 0\n3882 0 308 1 0 0\n1871 0 310 1 0 0\n1656 0 312 1 0 0\n1159 0 314 1 0 0\n";

const SEQ_K255_DATA: &str = "1101110111012200644467f0c5de351d8dcce328461d08b5d7b243666d94abda7a29915777e478bc596d2fab7a1b7aab13569cff4b991af1de2290db843b93f19b34be38703c5cc9140111011201110112011201110110001201120112011201140113011101120111011101140113011201130114011101120112011101130113011401120114011301130114011301140114011201120111011101140114011301110113011301110114011301130114011101110111011401140112011101210018f97748b05b991e00c96a3b15521b521507869ac1d2e4222ab997525815e986663e7128a1df8b6ed734cc8d8ba348acf026eee6838b4cb98c2456a280e476db13011401130114011401120112011101140114011401130112011301100014011301120112011101110113011201120111011401120114011401";

const SEQ_MULTIK9_RECORDS: &str = "64080 0 0 2 1 0\n59715 0 8 1 0 0\n58618 0 10 1 0 0\n42254 0 12 1 0 0\n37945 0 14 1 0 0\n37865 0 16 1 0 0\n20708 0 18 1 0 0\n20389 0 20 1 0 0\n17299 0 22 1 0 0\n16020 0 24 1 0 0\n14654 0 26 1 0 0\n3663 0 28 1 0 0\n59242 0 30 1 0 0\n58466 0 32 1 0 0\n56950 0 34 1 0 0\n56902 0 36 1 0 0\n56761 0 38 1 0 0\n56210 0 40 1 0 0\n56182 0 42 1 0 0\n55965 0 44 1 0 0\n55845 0 46 1 0 0\n52711 0 48 1 0 0\n52663 0 50 1 0 0\n46958 0 52 1 0 0\n43478 0 54 1 0 0\n42840 0 56 1 1 0\n41558 0 62 1 0 0\n40361 0 64 1 0 0\n38281 0 66 1 0 0\n37427 0 68 1 0 0\n37256 0 70 1 0 0\n36062 0 72 1 0 0\n36059 0 74 1 0 0\n35160 0 76 1 0 0\n35107 0 78 1 0 0\n34915 0 80 1 0 0\n34355 0 82 1 0 0\n31194 0 84 1 0 0\n31000 0 86 1 0 0\n30436 0 88 1 0 0\n30375 0 90 1 0 0\n28232 0 92 1 1 0\n28123 0 98 1 0 0\n27253 0 100 1 0 0\n26773 0 102 1 0 0\n25399 0 104 1 0 0\n25160 0 106 1 0 0\n25112 0 108 1 0 0\n22674 0 110 1 0 0\n22052 0 112 1 0 0\n18637 0 114 1 0 0\n17953 0 116 1 0 0\n14237 0 118 1 0 0\n14045 0 120 1 0 0\n13177 0 122 1 0 0\n13165 0 124 1 0 0\n9570 0 126 1 0 0\n9356 0 128 1 0 0\n9014 0 130 1 0 0\n8588 0 132 1 0 0\n6349 0 134 1 0 0\n6278 0 136 1 0 0\n";

const SEQ_MULTIK9_DATA: &str = "2100000050fa10001403110314031303140313031303120312031103120312011201110110001301120111011201100011011101120112012300000058a712011401110111011401120111011301120112011101140114011401130124000000486e14011401140111011201110112011301130113011401140113011301130113011201130113011201";

const SEQ_MULTIK11_RECORDS: &str = "64080 0 0 1 0 0\n59715 0 2 1 0 0\n58618 0 4 1 0 0\n42254 0 6 1 0 0\n37945 0 8 1 0 0\n37865 0 10 1 0 0\n20708 0 12 1 0 0\n20389 0 14 1 1 0\n17299 0 20 1 0 0\n14654 0 22 1 0 0\n3663 0 24 1 0 0\n59242 0 26 1 0 0\n58466 0 28 1 0 0\n56950 0 30 1 0 0\n56902 0 32 1 0 0\n56761 0 34 1 0 0\n56738 0 36 1 0 0\n56182 0 38 1 0 0\n55965 0 40 1 0 0\n55845 0 42 1 0 0\n52711 0 44 1 0 0\n52663 0 46 1 0 0\n46958 0 48 1 0 0\n43478 0 50 1 0 0\n42840 0 52 1 1 0\n41558 0 58 1 0 0\n40361 0 60 1 0 0\n38281 0 62 1 0 0\n37427 0 64 1 0 0\n37256 0 66 1 0 0\n36062 0 68 1 0 0\n36059 0 70 1 0 0\n35160 0 72 1 0 0\n35107 0 74 1 0 0\n34915 0 76 1 0 0\n34355 0 78 1 0 0\n31194 0 80 1 0 0\n31000 0 82 1 0 0\n30436 0 84 1 1 0\n30375 0 90 1 0 0\n30345 0 92 1 0 0\n28123 0 94 1 0 0\n27253 0 96 1 0 0\n26773 0 98 1 0 0\n25399 0 100 1 0 0\n25160 0 102 1 0 0\n25112 0 104 1 0 0\n22674 0 106 1 0 0\n22052 0 108 1 0 0\n18637 0 110 1 0 0\n17953 0 112 1 0 0\n14237 0 114 1 0 0\n14045 0 116 1 0 0\n13177 0 118 1 0 0\n13165 0 120 1 0 0\n9570 0 122 1 0 0\n9356 0 124 1 0 0\n9014 0 126 1 0 0\n8588 0 128 1 0 0\n6349 0 130 1 0 0\n6278 0 132 1 0 0\n";

const SEQ_MULTIK11_DATA: &str = "100014031103140313031403130323000000a54f12031103120312011201110110001301100011011201120111011101120112012300008058a7120114011101110114011201110113011201120111011401140124000080e4761301140114011401140111011201110112011301130113011401140113011301130113011201130113011201";

const READ_GRAPH_MERCY: &str = "01000000000000002e0000000000000051000000000000007e0000000000000001000000000000002e0000000000000051000000000000007e00000000000000";

const READ_MERCY_MERCY: &str = "e1040000000000008e0200000000000032050000000000003d02000000000000d1050000000000009e010000000000009101000000000000de05000000000000de050000000000009101000000000000";

const READ_K255_MERCY: &str = "";

const READ_GRAPH_COUNTING: &[(usize, usize)] = &[(2, 1), (4, 5)];

const READ_MERCY_COUNTING: &[(usize, usize)] = &[(1, 270), (2, 23)];

const ITERATE_K9_DATA: &str = "0050fae400000000";

const ITERATE_K255_DATA: &str = "917f8704bb95e98190acb60321b521057160a8592c4d2e52927b291555916ea8e6138782fabde8664dc3dc18388ac47a6fe26ebeb8c8940b4862253a486eb7cd00000000";

static NEXT_TEMP_DIR: AtomicUsize = AtomicUsize::new(0);

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "megahit-sorting-{}-{}",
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

fn fasta_records(path: &str) -> Vec<Vec<u8>> {
    parse_fastx(&fs::read(path).unwrap())
        .unwrap()
        .into_iter()
        .map(|record| record.sequence)
        .collect()
}

fn build_library(path: &Path, reads: &[Vec<u8>]) -> PathBuf {
    let fasta = path.with_extension("fa");
    let mut input = Vec::new();
    for (index, read) in reads.iter().enumerate() {
        writeln!(input, ">read{index}").unwrap();
        input.extend_from_slice(read);
        input.push(b'\n');
    }
    fs::write(&fasta, input).unwrap();
    let config = path.with_extension("lib");
    fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
    SequenceLibCollection::build(&config, path).unwrap();
    config
}

fn core(command: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_megahit_core"))
        .arg(command)
        .args(args)
        .output()
        .unwrap()
}

fn run_read2sdbg(
    library: &Path,
    output: &Path,
    k: usize,
    minimum: usize,
    threads: usize,
    mercy: bool,
) -> Output {
    let mut args = vec![
        "-k".to_string(),
        k.to_string(),
        "--min_kmer_frequency".to_string(),
        minimum.to_string(),
        "--host_mem=1000000000".to_string(),
        "--num_cpu_threads".to_string(),
        threads.to_string(),
        "--read_lib_file".to_string(),
        library.display().to_string(),
        "--output_prefix".to_string(),
        output.display().to_string(),
        "--mem_flag".to_string(),
        "1".to_string(),
    ];
    if mercy {
        args.push("--need_mercy".to_string());
    }
    let refs = args.iter().map(String::as_str).collect::<Vec<_>>();
    core("read2sdbg", &refs)
}

fn run_seq2sdbg(output: &Path, k: usize, k_from: usize, extra: &[&str]) -> Output {
    let mut args = vec![
        "--kmer_size".to_string(),
        k.to_string(),
        "--kmer_from".to_string(),
        k_from.to_string(),
        "--host_mem=1000000000".to_string(),
        "-t".to_string(),
        "1".to_string(),
        "-o".to_string(),
        output.display().to_string(),
        "--mem_flag=1".to_string(),
    ];
    args.extend(extra.iter().map(|value| value.to_string()));
    let refs = args.iter().map(String::as_str).collect::<Vec<_>>();
    core("seq2sdbg", &refs)
}

fn expected_metadata(k: usize, words_per_tip_label: usize, records: &str) -> String {
    let mut expected = format!(
        "k {k}\nwords_per_tip_label {words_per_tip_label}\nnum_buckets 65536\nnum_files 1\n{records}"
    );
    let null = usize::MAX.to_string();
    for _ in records.lines().count()..65536 {
        writeln!(expected, "{null} {null} 0 0 0 0").unwrap();
    }
    expected
}

fn expected_empty_metadata(k: usize, words_per_tip_label: usize) -> String {
    let mut expected = format!(
        "k {k}\nwords_per_tip_label {words_per_tip_label}\nnum_buckets 65536\nnum_files 0\n"
    );
    let null = usize::MAX.to_string();
    for _ in 0..65536 {
        writeln!(expected, "{null} {null} 0 0 0 0").unwrap();
    }
    expected
}

fn expected_counting(nonzero: &[(usize, usize)]) -> String {
    let mut expected = String::new();
    for multiplicity in 1..=MAX_MULTIPLICITY as usize {
        let count = nonzero
            .iter()
            .find(|&&(value, _)| value == multiplicity)
            .map(|&(_, count)| count)
            .unwrap_or(0);
        writeln!(expected, "{multiplicity} {count}").unwrap();
    }
    expected
}

fn assert_sdbg(prefix: &Path, k: usize, words_per_tip_label: usize, records: &str, data: &str) {
    assert_eq!(
        fs::read(suffixed(prefix, ".sdbg.0")).unwrap(),
        hex_bytes(data)
    );
    assert_eq!(
        fs::read_to_string(suffixed(prefix, ".sdbg_info")).unwrap(),
        expected_metadata(k, words_per_tip_label, records)
    );
}

fn decoded_sdbg(prefix: &Path) -> Vec<(usize, Vec<u8>)> {
    let metadata = fs::read_to_string(suffixed(prefix, ".sdbg_info")).unwrap();
    let mut lines = metadata.lines();
    let k = lines.next().unwrap().strip_prefix("k ").unwrap();
    assert!(!k.is_empty());
    let words_per_tip_label = lines
        .next()
        .unwrap()
        .strip_prefix("words_per_tip_label ")
        .unwrap()
        .parse::<usize>()
        .unwrap();
    lines.next();
    lines.next();
    let files = lines
        .map(|line| {
            let values = line.split_whitespace().collect::<Vec<_>>();
            (
                values[0].parse::<usize>().unwrap(),
                values[1].parse::<usize>().unwrap(),
                values[2].parse::<usize>().unwrap(),
                values[3].parse::<usize>().unwrap(),
                values[4].parse::<usize>().unwrap(),
                values[5].parse::<usize>().unwrap(),
            )
        })
        .filter(|(bucket, file, _, _, _, _)| *bucket != usize::MAX && *file != usize::MAX)
        .collect::<Vec<_>>();
    let mut decoded = Vec::new();
    for (bucket, file, offset, items, _, _) in files {
        let bytes = fs::read(suffixed(prefix, &format!(".sdbg.{file}"))).unwrap();
        let mut cursor = offset;
        for _ in 0..items {
            let start = cursor;
            let item = u16::from_le_bytes(bytes[cursor..cursor + 2].try_into().unwrap());
            cursor += 2;
            if item >> 8 == 255 {
                cursor += 2;
            }
            if item & 0x20 != 0 {
                cursor += words_per_tip_label * 4;
            }
            decoded.push((bucket, bytes[start..cursor].to_vec()));
        }
        assert!(cursor <= bytes.len());
    }
    decoded.sort();
    decoded
}

fn write_contigs(path: &Path, records: &[(&str, &str, &str)]) {
    let mut fasta = Vec::new();
    let mut bases = 0;
    for (name, sequence, comment) in records {
        writeln!(fasta, ">{name} {comment}").unwrap();
        writeln!(fasta, "{sequence}").unwrap();
        bases += sequence.len();
    }
    fs::write(path, fasta).unwrap();
    fs::write(
        suffixed(path, ".info"),
        format!("{} {bases}\n", records.len()),
    )
    .unwrap();
}

fn bundled_mercy_reads() -> Vec<Vec<u8>> {
    let first = fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r3_1.fa"));
    let second = fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/r3_2.fa"));
    vec![
        first[0].clone(),
        second[0].clone(),
        first[3].clone(),
        second[3].clone(),
    ]
}

fn loop_300() -> Vec<u8> {
    fasta_records(concat!(env!("CARGO_MANIFEST_DIR"), "/../test_data/loop.fa"))[0][..300].to_vec()
}

#[test]
fn read2sdbg_matches_cpp_graph_and_deterministic_threaded_records() {
    let temp = TempDir::new();
    let library = temp.path("graph-library");
    build_library(&library, &vec![b"AACCGGTTACGTAACCGGTT".to_vec(); 2]);
    let output = temp.path("graph");
    let result = run_read2sdbg(&library, &output, 9, 2, 1, false);
    assert!(result.status.success(), "{result:?}");
    assert!(result.stdout.is_empty());
    assert_sdbg(&output, 9, 1, READ_GRAPH_RECORDS, READ_GRAPH_DATA);
    assert_eq!(
        fs::read(suffixed(&output, ".mercy_cand.0")).unwrap(),
        hex_bytes(READ_GRAPH_MERCY)
    );
    assert_eq!(
        fs::read_to_string(suffixed(&output, ".counting")).unwrap(),
        expected_counting(READ_GRAPH_COUNTING)
    );

    let threaded = temp.path("graph-threaded");
    let repeated = temp.path("graph-repeated");
    for prefix in [&threaded, &repeated] {
        let result = run_read2sdbg(&library, prefix, 9, 2, 4, false);
        assert!(result.status.success(), "{result:?}");
        assert_eq!(decoded_sdbg(prefix), decoded_sdbg(&output));
    }
    for suffix in [".sdbg_info", ".mercy_cand.0", ".counting"] {
        assert_eq!(
            fs::read(suffixed(&threaded, suffix)).unwrap(),
            fs::read(suffixed(&repeated, suffix)).unwrap()
        );
    }
    for file in 0..4 {
        assert_eq!(
            fs::read(suffixed(&threaded, &format!(".sdbg.{file}"))).unwrap(),
            fs::read(suffixed(&repeated, &format!(".sdbg.{file}"))).unwrap()
        );
    }
}

#[test]
fn read2sdbg_mercy_and_empty_match_cpp() {
    let temp = TempDir::new();
    let library = temp.path("mercy-library");
    build_library(&library, &bundled_mercy_reads());
    let output = temp.path("mercy");
    let result = run_read2sdbg(&library, &output, 21, 2, 1, true);
    assert!(result.status.success(), "{result:?}");
    assert_sdbg(&output, 21, 2, READ_MERCY_RECORDS, READ_MERCY_DATA);
    assert_eq!(
        fs::read(suffixed(&output, ".mercy_cand.0")).unwrap(),
        hex_bytes(READ_MERCY_MERCY)
    );
    assert_eq!(
        fs::read_to_string(suffixed(&output, ".counting")).unwrap(),
        expected_counting(READ_MERCY_COUNTING)
    );

    let empty_library = temp.path("empty-library");
    build_library(&empty_library, &[]);
    let empty = temp.path("empty");
    let result = run_read2sdbg(&empty_library, &empty, 21, 2, 1, true);
    assert!(result.status.success(), "{result:?}");
    assert!(fs::read(suffixed(&empty, ".sdbg.0")).unwrap().is_empty());
    assert!(
        fs::read(suffixed(&empty, ".mercy_cand.0"))
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        fs::read_to_string(suffixed(&empty, ".sdbg_info")).unwrap(),
        expected_empty_metadata(21, 2)
    );
    assert_eq!(
        fs::read_to_string(suffixed(&empty, ".counting")).unwrap(),
        expected_counting(&[])
    );
}

#[test]
fn read2sdbg_k255_matches_cpp() {
    let temp = TempDir::new();
    let library = temp.path("k255-library");
    build_library(&library, &[loop_300()]);
    let output = temp.path("k255");
    let result = run_read2sdbg(&library, &output, 255, 1, 1, false);
    assert!(result.status.success(), "{result:?}");
    assert_sdbg(&output, 255, 16, READ_K255_RECORDS, READ_K255_DATA);
    assert_eq!(
        fs::read(suffixed(&output, ".mercy_cand.0")).unwrap(),
        hex_bytes(READ_K255_MERCY)
    );
    assert!(!suffixed(&output, ".counting").exists());
}

fn count(library: &Path, output: &Path) {
    let result = core(
        "count",
        &[
            "-k",
            "21",
            "-m",
            "2",
            "--host_mem",
            "1000000000",
            "--num_cpu_threads",
            "1",
            "--read_lib_file",
            library.to_str().unwrap(),
            "--output_prefix",
            output.to_str().unwrap(),
            "--mem_flag",
            "2",
        ],
    );
    assert!(result.status.success(), "{result:?}");
}

#[test]
fn seq2sdbg_mercy_and_empty_match_cpp() {
    let temp = TempDir::new();
    let library = temp.path("mercy-library");
    build_library(&library, &bundled_mercy_reads());
    let edges = temp.path("edges");
    count(&library, &edges);
    let output = temp.path("mercy");
    let result = run_seq2sdbg(
        &output,
        21,
        0,
        &["--input_prefix", edges.to_str().unwrap(), "--need_mercy"],
    );
    assert!(result.status.success(), "{result:?}");
    assert_sdbg(&output, 21, 2, SEQ_MERCY_RECORDS, SEQ_MERCY_DATA);

    let empty_library = temp.path("empty-library");
    build_library(&empty_library, &[]);
    let empty_edges = temp.path("empty-edges");
    count(&empty_library, &empty_edges);
    let empty = temp.path("empty");
    let result = run_seq2sdbg(
        &empty,
        21,
        0,
        &[
            "--input_prefix",
            empty_edges.to_str().unwrap(),
            "--need_mercy",
        ],
    );
    assert!(result.status.success(), "{result:?}");
    assert!(fs::read(suffixed(&empty, ".sdbg.0")).unwrap().is_empty());
    assert_eq!(
        fs::read_to_string(suffixed(&empty, ".sdbg_info")).unwrap(),
        expected_empty_metadata(21, 2)
    );
}

#[test]
fn seq2sdbg_multik_loop_extension_matches_cpp() {
    let temp = TempDir::new();
    let contigs = temp.path("contigs.fa");
    let loop_sequence = String::from_utf8(loop_300()[..30].to_vec()).unwrap();
    write_contigs(
        &contigs,
        &[
            ("loop", &loop_sequence, "flag=2 multi=1.0"),
            ("plain", "AACCGGTTACGTAACCGGTT", "flag=0 multi=2.6"),
        ],
    );
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    for (k, records, data) in [
        (9, SEQ_MULTIK9_RECORDS, SEQ_MULTIK9_DATA),
        (11, SEQ_MULTIK11_RECORDS, SEQ_MULTIK11_DATA),
    ] {
        let output = temp.path(&format!("k{k}"));
        let result = run_seq2sdbg(
            &output,
            k,
            7,
            &[
                "--contig",
                contigs.to_str().unwrap(),
                "--bubble",
                bubbles.to_str().unwrap(),
            ],
        );
        assert!(result.status.success(), "{result:?}");
        assert_sdbg(&output, k, 1, records, data);
    }
}

#[test]
fn seq2sdbg_k255_matches_cpp() {
    let temp = TempDir::new();
    let contigs = temp.path("contigs.fa");
    let sequence = String::from_utf8(loop_300()).unwrap();
    write_contigs(&contigs, &[("loop", &sequence, "flag=0 multi=1.0")]);
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    let output = temp.path("k255");
    let result = run_seq2sdbg(
        &output,
        255,
        0,
        &[
            "--contig",
            contigs.to_str().unwrap(),
            "--bubble",
            bubbles.to_str().unwrap(),
        ],
    );
    assert!(result.status.success(), "{result:?}");
    assert_sdbg(&output, 255, 16, SEQ_K255_RECORDS, SEQ_K255_DATA);
}

#[test]
fn read2sdbg_k1_supports_zero_length_nodes_and_empty_input() {
    let temp = TempDir::new();
    let library = temp.path("k1-library");
    let mut reads = vec![b"ACGA".to_vec(); 1024];
    reads.push(b"A".to_vec());
    reads.push(b"AC".to_vec());
    build_library(&library, &reads);
    let options = Read2SdbgOptions {
        k: 1,
        solid_threshold: 1,
        host_mem: 1_000_000.0,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: temp.path("k1-output"),
        mem_flag: 1,
        need_mercy: false,
    };
    let counts = count_read_buckets(&options).unwrap();
    assert!(counts.bucket_sizes.iter().sum::<usize>() > 0);
    assert!(counts.parallel_workers > 1);
    run_read(&options).unwrap();

    let empty_library = temp.path("k1-empty-library");
    build_library(&empty_library, &[]);
    let empty_output = temp.path("k1-empty-output");
    run_read(&Read2SdbgOptions {
        read_lib_file: empty_library,
        output_prefix: empty_output.clone(),
        ..options
    })
    .unwrap();
    assert!(
        fs::read(suffixed(&empty_output, ".sdbg.0"))
            .unwrap()
            .is_empty()
    );
}

#[test]
fn low_memory_batches_preserve_cpp_artifacts() {
    let temp = TempDir::new();
    let library = temp.path("graph-library");
    build_library(&library, &vec![b"AACCGGTTACGTAACCGGTT".to_vec(); 2]);
    let read_output = temp.path("read-bounded");
    let read_stats = run_read(&Read2SdbgOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: 1.0,
        n_threads: 1,
        read_lib_file: library,
        output_prefix: read_output.clone(),
        mem_flag: 0,
        need_mercy: false,
    })
    .unwrap();
    assert!(read_stats.memory_passes > 1);
    assert_sdbg(&read_output, 9, 1, READ_GRAPH_RECORDS, READ_GRAPH_DATA);

    let contigs = temp.path("contigs.fa");
    write_contigs(
        &contigs,
        &[("plain", "AACCGGTTACGTAACCGGTT", "flag=0 multi=2.0")],
    );
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    let seq_output = temp.path("seq-bounded");
    let seq_stats = run_seq(&Seq2SdbgOptions {
        host_mem: 1.0,
        n_threads: 1,
        k: 9,
        contig: contigs.clone(),
        bubble_seq: bubbles.clone(),
        output_prefix: seq_output.clone(),
        mem_flag: 0,
        ..Default::default()
    })
    .unwrap();
    assert!(seq_stats.memory_passes > 1);
    let single_output = temp.path("seq-single");
    let single = run_seq2sdbg(
        &single_output,
        9,
        0,
        &[
            "--contig",
            contigs.to_str().unwrap(),
            "--bubble",
            bubbles.to_str().unwrap(),
        ],
    );
    assert!(single.status.success(), "{single:?}");
    assert_eq!(
        fs::read(suffixed(&seq_output, ".sdbg.0")).unwrap(),
        fs::read(suffixed(&single_output, ".sdbg.0")).unwrap()
    );
    assert_eq!(
        fs::read(suffixed(&seq_output, ".sdbg_info")).unwrap(),
        fs::read(suffixed(&single_output, ".sdbg_info")).unwrap()
    );
}

fn decoded_iterative_edges(prefix: &Path) -> Vec<Vec<u8>> {
    let info = fs::read_to_string(suffixed(prefix, ".edges.info")).unwrap();
    let words_per_edge = info
        .lines()
        .find_map(|line| line.strip_prefix("words_per_edge "))
        .unwrap()
        .parse::<usize>()
        .unwrap();
    let data = fs::read(suffixed(prefix, ".edges.0")).unwrap();
    assert_eq!(data.len() % (words_per_edge * 4), 0);
    let mut records = data
        .chunks_exact(words_per_edge * 4)
        .map(|record| record.to_vec())
        .collect::<Vec<_>>();
    records.sort();
    records
}

#[test]
fn rayon_workers_preserve_multirecord_semantics() {
    let temp = TempDir::new();
    let concurrency_library = temp.path("concurrency-library");
    build_library(
        &concurrency_library,
        &vec![b"AACCGGTTACGTAACCGGTT".to_vec(); 64],
    );
    let concurrency_stats = run_read(&Read2SdbgOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        read_lib_file: concurrency_library,
        output_prefix: temp.path("concurrency-output"),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();
    assert!(concurrency_stats.parallel_workers > 1);

    let library = temp.path("graph-library");
    build_library(&library, &vec![b"AACCGGTTACGTAACCGGTT".to_vec(); 2]);
    let read_output = temp.path("read-parallel");
    let _read_stats = run_read(&Read2SdbgOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: read_output.clone(),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();
    let read_single = temp.path("read-single");
    run_read(&Read2SdbgOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: 1_000_000_000.0,
        n_threads: 1,
        read_lib_file: temp.path("graph-library"),
        output_prefix: read_single.clone(),
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();
    assert_sdbg(&read_single, 9, 1, READ_GRAPH_RECORDS, READ_GRAPH_DATA);
    assert_eq!(decoded_sdbg(&read_output), decoded_sdbg(&read_single));

    let contigs = temp.path("contigs.fa");
    let owned = (0..64)
        .map(|position| {
            (
                format!("contig-{position}"),
                loop_300()[position..position + 32].to_vec(),
                "flag=0 multi=2.0".to_string(),
            )
        })
        .collect::<Vec<_>>();
    let records = owned
        .iter()
        .map(|(name, sequence, comment)| {
            (
                name.as_str(),
                std::str::from_utf8(sequence).unwrap(),
                comment.as_str(),
            )
        })
        .collect::<Vec<_>>();
    write_contigs(&contigs, &records);
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    let seq_parallel = temp.path("seq-parallel");
    let seq_stats = run_seq(&Seq2SdbgOptions {
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        k: 9,
        contig: contigs.clone(),
        bubble_seq: bubbles.clone(),
        output_prefix: seq_parallel.clone(),
        mem_flag: 1,
        ..Default::default()
    })
    .unwrap();
    assert!(seq_stats.parallel_workers > 1);
    let seq_single = temp.path("seq-single");
    run_seq(&Seq2SdbgOptions {
        host_mem: 1_000_000_000.0,
        n_threads: 1,
        k: 9,
        contig: contigs.clone(),
        bubble_seq: bubbles.clone(),
        output_prefix: seq_single.clone(),
        mem_flag: 1,
        ..Default::default()
    })
    .unwrap();
    assert_eq!(decoded_sdbg(&seq_parallel), decoded_sdbg(&seq_single));

    let sequence = String::from_utf8(loop_300()).unwrap();
    let reads = temp.path("iterate-reads");
    build_library(&reads, &vec![sequence.as_bytes().to_vec(); 8]);
    let mut owned = Vec::new();
    for position in (0..=40).step_by(4) {
        owned.push((
            format!("left-{position}"),
            sequence[position..position + 11].to_string(),
            "flag=0 multi=1.0".to_string(),
        ));
        owned.push((
            format!("shifted-{position}"),
            sequence[position + 1..position + 12].to_string(),
            "flag=0 multi=1.0".to_string(),
        ));
    }
    let records = owned
        .iter()
        .map(|(name, sequence, comment)| (name.as_str(), sequence.as_str(), comment.as_str()))
        .collect::<Vec<_>>();
    let iterate_contigs = temp.path("iterate-contigs.fa");
    write_contigs(&iterate_contigs, &records);
    let iterate_single = temp.path("iterate-single");
    let single_stats = run_iteration(&IterateOptions {
        contig_file: iterate_contigs.clone(),
        bubble_file: bubbles.clone(),
        read_file: suffixed(&reads, ".bin"),
        num_cpu_threads: 1,
        kmer_k: 9,
        step: 2,
        output_prefix: iterate_single.clone(),
    })
    .unwrap();
    assert!(single_stats.iterative_edges > 1);
    let iterate_parallel = temp.path("iterate-parallel");
    let parallel_stats = run_iteration(&IterateOptions {
        contig_file: iterate_contigs.clone(),
        bubble_file: bubbles.clone(),
        read_file: suffixed(&reads, ".bin"),
        num_cpu_threads: 4,
        kmer_k: 9,
        step: 2,
        output_prefix: iterate_parallel.clone(),
    })
    .unwrap();
    assert!(parallel_stats.parallel_workers > 1);
    assert_eq!(single_stats.aligned_reads, parallel_stats.aligned_reads);
    assert_eq!(single_stats.iterative_edges, parallel_stats.iterative_edges);
    assert_eq!(
        decoded_iterative_edges(&iterate_single),
        decoded_iterative_edges(&iterate_parallel)
    );
    let iterate_repeated = temp.path("iterate-repeated");
    run_iteration(&IterateOptions {
        contig_file: iterate_contigs,
        bubble_file: bubbles,
        read_file: suffixed(&reads, ".bin"),
        num_cpu_threads: 4,
        kmer_k: 9,
        step: 2,
        output_prefix: iterate_repeated.clone(),
    })
    .unwrap();
    assert_eq!(
        fs::read(suffixed(&iterate_parallel, ".edges.0")).unwrap(),
        fs::read(suffixed(&iterate_repeated, ".edges.0")).unwrap()
    );
    assert_eq!(
        fs::read_to_string(suffixed(&iterate_parallel, ".edges.info")).unwrap(),
        fs::read_to_string(suffixed(&iterate_repeated, ".edges.info")).unwrap()
    );
}

#[test]
fn mem_flag2_high_cardinality_output_respects_batch_budget() {
    const CHILD: &str = "MEGAHIT_HIGH_CARDINALITY_ALLOCATION_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "mem_flag2_high_cardinality_output_respects_batch_budget",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        return;
    }

    let temp = TempDir::new();
    let library = temp.path("high-cardinality-library");
    let mut state = 0x1234_5678_9abc_def0_u64;
    let sequence = (0..4_000_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state >> 62) as usize]
        })
        .collect::<Vec<_>>();
    build_library(&library, &[sequence]);
    let output = temp.path("high-cardinality-output");
    let options = Read2SdbgOptions {
        k: 255,
        solid_threshold: 2,
        host_mem: 32_000_000.0,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: output.clone(),
        mem_flag: 2,
        need_mercy: false,
    };
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let stats = run_read(&options).unwrap();
    let measured = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    println!(
        "high-cardinality allocation: measured={} estimated={}",
        measured, stats.estimated_peak_bytes
    );

    let cpp_output = temp.path("high-cardinality-cpp-output");
    let cpp = Command::new(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .join("release/megahit_core"),
    )
    .args([
        "read2sdbg",
        "-k",
        "255",
        "-m",
        "2",
        "--host_mem",
        "32000000",
        "--num_cpu_threads",
        "4",
        "--read_lib_file",
        options.read_lib_file.to_str().unwrap(),
        "--output_prefix",
        cpp_output.to_str().unwrap(),
        "--mem_flag",
        "2",
    ])
    .output()
    .unwrap();
    assert!(cpp.status.success(), "{cpp:?}");
    let mut rust_records = decoded_sdbg(&output);
    let mut cpp_records = decoded_sdbg(&cpp_output);
    rust_records.sort();
    cpp_records.sort();
    assert_eq!(rust_records, cpp_records);
    assert!(
        measured <= 64_000_000,
        "measured {measured} exceeds 64000000-byte bound"
    );
    assert!(
        measured <= stats.estimated_peak_bytes + 65_536,
        "measured {measured}, tracked {}",
        stats.estimated_peak_bytes
    );
}

#[test]
fn measured_allocation_tracks_packed_inputs() {
    const CHILD: &str = "MEGAHIT_SORTING_ALLOCATION_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "measured_allocation_tracks_packed_inputs",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(output.status.success(), "{output:?}");
        return;
    }

    let temp = TempDir::new();
    let library = temp.path("short-library");
    let mut binary = std::io::BufWriter::new(fs::File::create(suffixed(&library, ".bin")).unwrap());
    for _ in 0..100_000 {
        binary.write_all(&100_u32.to_le_bytes()).unwrap();
        for _ in 0..7 {
            binary.write_all(&0_u32.to_le_bytes()).unwrap();
        }
    }
    binary.flush().unwrap();
    drop(binary);
    fs::write(
        suffixed(&library, ".lib_info"),
        "10000000 100000\nshort\n0 100000 100 0\n",
    )
    .unwrap();

    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let output = temp.path("read-allocation");
    let read_stats = run_read(&Read2SdbgOptions {
        k: 255,
        solid_threshold: 2,
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: output,
        mem_flag: 1,
        need_mercy: false,
    })
    .unwrap();
    let read_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert!(
        read_stats.resident_input_bytes <= 5_000_000,
        "resident input {}",
        read_stats.resident_input_bytes
    );
    assert!(
        read_peak <= read_stats.estimated_peak_bytes + 65_536,
        "measured {read_peak}, tracked {}",
        read_stats.estimated_peak_bytes
    );

    let edges = temp.path("unique-edges");
    let mut edge_data =
        std::io::BufWriter::new(fs::File::create(suffixed(&edges, ".edges.0")).unwrap());
    for value in 0..100_000_u32 {
        edge_data.write_all(&value.to_le_bytes()).unwrap();
        edge_data.write_all(&1_u32.to_le_bytes()).unwrap();
    }
    edge_data.flush().unwrap();
    drop(edge_data);
    fs::write(
        suffixed(&edges, ".edges.info"),
        "kmer_size 21\nwords_per_edge 2\nnum_files 1\nnum_buckets 0\nnum_edges 100000\nis_sorted 0\n",
    )
    .unwrap();
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let output = temp.path("seq-allocation");
    let seq_stats = run_seq(&Seq2SdbgOptions {
        host_mem: 1_000_000_000.0,
        n_threads: 4,
        k: 255,
        input_prefix: edges,
        output_prefix: output,
        mem_flag: 1,
        need_mercy: false,
        ..Default::default()
    })
    .unwrap();
    let seq_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert_eq!(seq_stats.auxiliary_lookup_bytes, 0);
    assert!(
        seq_peak <= seq_stats.estimated_peak_bytes + 65_536,
        "measured {seq_peak}, tracked {}",
        seq_stats.estimated_peak_bytes
    );
    println!(
        "allocation evidence: read input={} read peak={} read estimate={} seq peak={} seq estimate={}",
        read_stats.resident_input_bytes,
        read_peak,
        read_stats.estimated_peak_bytes,
        seq_peak,
        seq_stats.estimated_peak_bytes
    );
}

#[test]
fn row_producing_allocation_respects_batch_budget() {
    const CHILD: &str = "MEGAHIT_SORTING_ROW_ALLOCATION_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "row_producing_allocation_respects_batch_budget",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(output.status.success(), "{output:?}");
        return;
    }

    let mut unique = Vec::new();
    for index in 0..32_u64 {
        let mut state = index + 1;
        let mut sequence = Vec::new();
        for _ in 0..1000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            sequence.push(b"ACGT"[(state & 3) as usize]);
        }
        unique.push(sequence);
    }
    let reads = unique
        .iter()
        .flat_map(|sequence| [sequence.clone(), sequence.clone()])
        .collect::<Vec<_>>();
    let temp = TempDir::new();
    let library = temp.path("row-library");
    build_library(&library, &reads);

    const HOST_MEM: f64 = 16_000_000.0;
    let read_options = Read2SdbgOptions {
        k: 9,
        solid_threshold: 2,
        host_mem: HOST_MEM,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: temp.path("read-rows"),
        mem_flag: 0,
        need_mercy: false,
    };
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let read_count = count_read_buckets(&read_options).unwrap();
    let read_count_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert!(read_count.bucket_sizes.iter().sum::<usize>() > 0);
    assert!(read_count.parallel_workers > 1);
    assert!(
        read_count_peak <= read_count.estimated_peak_bytes + 65_536,
        "read counting measured {read_count_peak}, tracked {}",
        read_count.estimated_peak_bytes
    );
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let read_stats = run_read(&read_options).unwrap();
    let read_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert!(read_stats.sdbg.lv1_iterations > 1);
    assert!(read_stats.sdbg.differential_offsets > 0);
    assert_eq!(read_stats.sdbg.temp_files_remaining, 0);
    assert!(read_stats.memory_passes > 1);
    assert!(
        read_peak <= read_stats.estimated_peak_bytes + 65_536,
        "read measured {read_peak}, tracked {}",
        read_stats.estimated_peak_bytes
    );
    assert!(
        (read_peak as f64) <= HOST_MEM,
        "read measured {read_peak}, host memory {HOST_MEM}"
    );

    let records = unique
        .iter()
        .enumerate()
        .flat_map(|(index, sequence)| {
            let name = format!("row-{index}");
            let sequence = String::from_utf8(sequence.clone()).unwrap();
            [
                (
                    name.clone(),
                    sequence.clone(),
                    "flag=0 multi=2.0".to_string(),
                ),
                (name, sequence, "flag=0 multi=2.0".to_string()),
            ]
        })
        .collect::<Vec<_>>();
    let contig_refs = records
        .iter()
        .map(|(name, sequence, comment)| (name.as_str(), sequence.as_str(), comment.as_str()))
        .collect::<Vec<_>>();
    let contigs = temp.path("row-contigs.fa");
    write_contigs(&contigs, &contig_refs);
    let bubbles = temp.path("row-bubbles.fa");
    write_contigs(&bubbles, &[]);
    let seq_options = Seq2SdbgOptions {
        host_mem: HOST_MEM,
        n_threads: 4,
        k: 9,
        contig: contigs,
        bubble_seq: bubbles,
        output_prefix: temp.path("seq-rows"),
        mem_flag: 0,
        ..Default::default()
    };
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let seq_count = count_sequence_buckets(&seq_options).unwrap();
    let seq_count_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert_eq!(seq_count.auxiliary_lookup_bytes, 0);
    assert!(seq_count.parallel_workers > 1);
    assert!(
        seq_count_peak <= seq_count.estimated_peak_bytes + 65_536,
        "sequence counting measured {seq_count_peak}, tracked {}",
        seq_count.estimated_peak_bytes
    );
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let seq_stats = run_seq(&seq_options).unwrap();
    let seq_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert!(seq_stats.lv1_iterations > 1);
    assert!(seq_stats.differential_offsets > 0);
    assert_eq!(seq_stats.temp_files_remaining, 0);
    assert!(seq_stats.memory_passes > 1);
    assert!(
        seq_peak <= seq_stats.estimated_peak_bytes + 65_536,
        "sequence measured {seq_peak}, tracked {}",
        seq_stats.estimated_peak_bytes
    );
    assert!(
        (seq_peak as f64) <= HOST_MEM,
        "sequence measured {seq_peak}, host memory {HOST_MEM}"
    );
    println!(
        "row allocation evidence: read count={}/{} peak={}/{} seq count={}/{} peak={}/{} passes={}/{}",
        read_count_peak,
        read_count.estimated_peak_bytes,
        read_peak,
        read_stats.estimated_peak_bytes,
        seq_count_peak,
        seq_count.estimated_peak_bytes,
        seq_peak,
        seq_stats.estimated_peak_bytes,
        read_stats.memory_passes,
        seq_stats.memory_passes
    );
    println!(
        "row totals: read={} sequence={}",
        read_count.bucket_sizes.iter().sum::<usize>(),
        seq_count.bucket_sizes.iter().sum::<usize>()
    );
}

#[test]
fn mercy_read_allocation_respects_batch_budget() {
    const CHILD: &str = "MEGAHIT_SORTING_READ_MERCY_ALLOCATION_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "mercy_read_allocation_respects_batch_budget",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(output.status.success(), "{output:?}");
        return;
    }

    fn fill_de_bruijn(
        position: usize,
        period: usize,
        order: usize,
        state: &mut [usize],
        sequence: &mut Vec<u8>,
    ) {
        if position > order {
            if order % period == 0 {
                sequence.extend(state[1..=period].iter().map(|&base| b"ACGT"[base]));
            }
            return;
        }
        state[position] = state[position - period];
        fill_de_bruijn(position + 1, period, order, state, sequence);
        for base in state[position - period] + 1..4 {
            state[position] = base;
            fill_de_bruijn(position + 1, position, order, state, sequence);
        }
    }

    const NODE_BASES: usize = 7;
    const NODE_COUNT: usize = 1 << (2 * NODE_BASES);
    let mut de_bruijn = Vec::new();
    fill_de_bruijn(1, 1, NODE_BASES, &mut [0; 4 * NODE_BASES], &mut de_bruijn);
    assert_eq!(de_bruijn.len(), NODE_COUNT);
    de_bruijn.extend_from_slice(&de_bruijn[..NODE_BASES].to_vec());
    let reverse = de_bruijn
        .iter()
        .rev()
        .map(|&base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'T' => b'A',
            b'G' => b'C',
            _ => unreachable!(),
        })
        .collect::<Vec<_>>();
    let mut reads = Vec::new();
    for sequence in [&de_bruijn, &reverse] {
        reads.push(sequence.clone());
        reads.push(sequence.clone());
        reads.push(sequence.clone());
    }
    let mut solid_next = [0_u8; NODE_COUNT];
    for sequence in [&de_bruijn, &reverse] {
        for start in 0..NODE_COUNT {
            let mut node = 0_usize;
            for offset in 0..NODE_BASES {
                let base = b"ACGT"
                    .iter()
                    .position(|&base| base == sequence[start + offset])
                    .unwrap();
                node = (node << 2) | base;
            }
            let next = b"ACGT"
                .iter()
                .position(|&base| base == sequence[start + NODE_BASES])
                .unwrap();
            solid_next[node] |= 1 << next;
        }
    }
    let mut state = 1_u64;
    for _ in 0..64 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let mut node = state as usize & (NODE_COUNT - 1);
        let mut sequence = Vec::new();
        for position in 0..NODE_BASES {
            sequence.push(b"ACGT"[(node >> (2 * (NODE_BASES - position - 1))) & 3]);
        }
        for _ in NODE_BASES..64 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let mut base = state as usize & 3;
            while solid_next[node] & (1 << base) != 0 {
                base = (base + 1) & 3;
            }
            sequence.push(b"ACGT"[base]);
            node = ((node << 2) | base) & (NODE_COUNT - 1);
        }
        reads.push(sequence.clone());
        reads.push(sequence);
    }

    let temp = TempDir::new();
    let library = temp.path("read-mercy-library");
    build_library(&library, &reads);
    drop(reads);
    let options = Read2SdbgOptions {
        k: 7,
        solid_threshold: 3,
        host_mem: 64_000_000.0,
        n_threads: 4,
        read_lib_file: library,
        output_prefix: temp.path("read-mercy-rows"),
        mem_flag: 0,
        need_mercy: true,
    };

    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let count = count_read_buckets(&options).unwrap();
    let count_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    let candidate_bytes = fs::metadata(suffixed(&options.output_prefix, ".mercy_cand.0"))
        .unwrap()
        .len();
    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let stats = run_read(&options).unwrap();
    let run_peak = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    println!(
        "read mercy allocation evidence: candidates={} rows={}/{} passes={} solid={} mercy={} auxiliary={}/{} count={}/{} run={}/{}",
        candidate_bytes,
        count.bucket_sizes.iter().sum::<usize>(),
        stats.sdbg.item_count,
        stats.memory_passes,
        stats.solid_edges,
        stats.mercy_edges,
        count.auxiliary_lookup_bytes,
        stats.sdbg.auxiliary_lookup_bytes,
        count_peak,
        count.estimated_peak_bytes,
        run_peak,
        stats.estimated_peak_bytes
    );
    assert!(candidate_bytes > 0);
    assert!(count.bucket_sizes.iter().sum::<usize>() > 0);
    assert!(stats.sdbg.item_count > 0);
    assert!(count.parallel_workers > 1);
    assert!(stats.parallel_workers > 1);
    assert!(stats.memory_passes > 1);
    assert!(count.auxiliary_lookup_bytes >= 2 * candidate_bytes as usize);
    assert!(stats.sdbg.auxiliary_lookup_bytes >= 2 * candidate_bytes as usize);
    assert!(
        count.estimated_peak_bytes >= count.resident_input_bytes + count.auxiliary_lookup_bytes
    );
    assert!(
        stats.estimated_peak_bytes
            >= stats.resident_input_bytes + stats.sdbg.auxiliary_lookup_bytes
    );
    assert!(
        count_peak <= count.estimated_peak_bytes + 65_536,
        "mercy read counting measured {count_peak}, tracked {}",
        count.estimated_peak_bytes
    );
    assert!(
        run_peak <= stats.estimated_peak_bytes + 65_536,
        "mercy read run measured {run_peak}, tracked {}",
        stats.estimated_peak_bytes
    );
}

#[test]
fn mercy_sequence_count_tracks_preparation() {
    const CHILD: &str = "MEGAHIT_SORTING_MERCY_COUNT_CHILD";
    if std::env::var_os(CHILD).is_none() {
        let output = Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "mercy_sequence_count_tracks_preparation",
                "--test-threads=1",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        print!("{}", String::from_utf8_lossy(&output.stdout));
        assert!(output.status.success(), "{output:?}");
        return;
    }

    let temp = TempDir::new();
    let edges = temp.path("mercy-edges");
    let mut edge_data =
        std::io::BufWriter::new(fs::File::create(suffixed(&edges, ".edges.0")).unwrap());
    for value in 0..100_000_u32 {
        edge_data.write_all(&value.to_le_bytes()).unwrap();
        edge_data.write_all(&1_u32.to_le_bytes()).unwrap();
    }
    edge_data.flush().unwrap();
    drop(edge_data);
    fs::write(
        suffixed(&edges, ".edges.info"),
        "kmer_size 21\nwords_per_edge 2\nnum_files 1\nnum_buckets 0\nnum_edges 100000\nis_sorted 0\n",
    )
    .unwrap();
    let candidate_library = temp.path("candidate-library");
    build_library(&candidate_library, &[loop_300()[..100].to_vec()]);
    let candidate = fs::read(suffixed(&candidate_library, ".bin")).unwrap();
    let mut candidates =
        std::io::BufWriter::new(fs::File::create(suffixed(&edges, ".cand")).unwrap());
    for _ in 0..1000 {
        candidates.write_all(&candidate).unwrap();
    }
    candidates.flush().unwrap();
    drop(candidates);

    let before = CURRENT_ALLOCATED.load(Ordering::Relaxed);
    PEAK_ALLOCATED.store(before, Ordering::Relaxed);
    let stats = count_sequence_buckets(&Seq2SdbgOptions {
        host_mem: 16_000_000.0,
        n_threads: 4,
        k: 21,
        input_prefix: edges,
        output_prefix: temp.path("mercy-count"),
        mem_flag: 0,
        need_mercy: true,
        ..Default::default()
    })
    .unwrap();
    let measured = PEAK_ALLOCATED.load(Ordering::Relaxed) - before;
    assert!(stats.bucket_sizes.iter().sum::<usize>() > 0);
    assert!(stats.parallel_workers > 1);
    assert!(stats.auxiliary_lookup_bytes > 0);
    assert!(
        measured <= stats.estimated_peak_bytes + 65_536,
        "mercy counting measured {measured}, tracked {}",
        stats.estimated_peak_bytes
    );
    assert!(measured <= 16_000_000);
    println!(
        "mercy count evidence: measured={} estimate={} auxiliary={} rows={}",
        measured,
        stats.estimated_peak_bytes,
        stats.auxiliary_lookup_bytes,
        stats.bucket_sizes.iter().sum::<usize>()
    );
}

fn run_iterate(
    contigs: &Path,
    bubbles: &Path,
    reads: &Path,
    output: &Path,
    k: usize,
    threads: usize,
) -> Output {
    let read_file = suffixed(reads, ".bin");
    let read_file = read_file.to_string_lossy().into_owned();
    core(
        "iterate",
        &[
            "--contig_file",
            contigs.to_str().unwrap(),
            "-b",
            bubbles.to_str().unwrap(),
            "--read_file",
            read_file.as_str(),
            "--num_cpu_threads",
            &threads.to_string(),
            "-k",
            &k.to_string(),
            "--step=2",
            "--output_prefix",
            output.to_str().unwrap(),
        ],
    )
}

fn assert_iterative_edges(prefix: &Path, next_k: usize, data: &str) {
    let bytes = hex_bytes(data);
    let words_per_edge = (next_k * 2 + 16).div_ceil(32);
    assert_eq!(
        bytes.len(),
        words_per_edge * 4 * usize::from(!bytes.is_empty())
    );
    assert_eq!(fs::read(suffixed(prefix, ".edges.0")).unwrap(), bytes);
    assert_eq!(
        fs::read_to_string(suffixed(prefix, ".edges.info")).unwrap(),
        format!(
            "kmer_size {next_k}\nwords_per_edge {words_per_edge}\nnum_files 1\nnum_buckets 0\nnum_edges {}\nis_sorted 0\n",
            usize::from(!data.is_empty())
        )
    );
}

#[test]
fn iterate_matches_cpp_and_empty_and_threaded_duplicates() {
    let temp = TempDir::new();
    let library = temp.path("reads");
    build_library(&library, &vec![b"AACCGGTTACGTAACCGGTT".to_vec(); 2]);
    let contigs = temp.path("contigs.fa");
    write_contigs(
        &contigs,
        &[
            ("left", "AACCGGTTACG", "flag=0 multi=2.0"),
            ("shifted", "ACCGGTTACGT", "flag=0 multi=2.0"),
        ],
    );
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    let output = temp.path("iterate");
    let result = run_iterate(&contigs, &bubbles, &library, &output, 9, 1);
    assert!(result.status.success(), "{result:?}");
    assert_iterative_edges(&output, 11, ITERATE_K9_DATA);

    let threaded = temp.path("threaded");
    let repeated = temp.path("repeated");
    for prefix in [&threaded, &repeated] {
        let result = run_iterate(&contigs, &bubbles, &library, prefix, 9, 4);
        assert!(result.status.success(), "{result:?}");
        assert_iterative_edges(prefix, 11, ITERATE_K9_DATA);
    }
    assert_eq!(
        fs::read(suffixed(&threaded, ".edges.0")).unwrap(),
        fs::read(suffixed(&repeated, ".edges.0")).unwrap()
    );

    let empty = temp.path("empty");
    let result = run_iterate(&bubbles, &bubbles, &library, &empty, 9, 1);
    assert!(result.status.success(), "{result:?}");
    assert_iterative_edges(&empty, 11, "");
}

#[test]
fn iterate_next_k255_matches_cpp_and_rejects_overflow() {
    let temp = TempDir::new();
    let sequence = loop_300();
    let library = temp.path("reads");
    build_library(&library, &[sequence.clone()]);
    let contigs = temp.path("contigs.fa");
    let left = String::from_utf8(sequence[..255].to_vec()).unwrap();
    let shifted = String::from_utf8(sequence[1..256].to_vec()).unwrap();
    write_contigs(
        &contigs,
        &[
            ("left", &left, "flag=0 multi=1.0"),
            ("shifted", &shifted, "flag=0 multi=1.0"),
        ],
    );
    let bubbles = temp.path("bubbles.fa");
    write_contigs(&bubbles, &[]);
    let output = temp.path("iterate");
    let result = run_iterate(&contigs, &bubbles, &library, &output, 253, 1);
    assert!(result.status.success(), "{result:?}");
    assert_iterative_edges(&output, 255, ITERATE_K255_DATA);

    let result = run_iterate(&contigs, &bubbles, &library, &output, 255, 1);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("kmer_k + step"));
}

fn random_u64(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

#[test]
fn kmsort_thresholds_and_signed_offsets_match_std() {
    for len in [0, 1, 2, 63, 64, 65, 255, 256, 257, 1024] {
        let mut state = 0x4d59_5df4_d0f3_3173_u64;
        let mut values = (0..len)
            .map(|index| {
                if index % 4 == 0 {
                    0x42
                } else {
                    random_u64(&mut state) & 0xffff_ffff
                }
            })
            .collect::<Vec<_>>();
        let mut expected = values.clone();
        expected.sort_unstable();
        kmsort(&mut values);
        assert_eq!(values, expected, "length {len}");
    }

    let mut values = vec![i64::MAX, 0, -1, i64::MIN, 1, i64::MIN, i64::MAX];
    let mut state = 0x4d59_5df4_d0f3_3173_u64;
    values.extend((0..1024).map(|_| random_u64(&mut state) as i64));
    let mut expected = values.clone();
    expected.sort_unstable();
    kmsort(&mut values);
    assert_eq!(values, expected);
}

#[test]
fn kmsort_kmer_records_match_std_all_widths() {
    macro_rules! check_width {
        ($words:literal) => {{
            let mut state = 0x4d59_5df4_d0f3_3173_u64;
            let mut items = (0..1024_usize)
                .map(|index| {
                    let key = if index % 4 == 0 {
                        Kmer::<$words>::from_words([0x42; $words])
                    } else {
                        Kmer::<$words>::from_words(std::array::from_fn(|_| random_u64(&mut state)))
                    };
                    (key, index % 17)
                })
                .collect::<Vec<_>>();
            let mut expected = items.clone();
            expected.sort_unstable();
            kmsort(&mut items);
            assert_eq!(items, expected, "Kmer words={}", $words);
        }};
    }
    check_width!(1);
    check_width!(2);
    check_width!(3);
    check_width!(4);
    check_width!(5);
    check_width!(6);
    check_width!(7);
    check_width!(8);
}
