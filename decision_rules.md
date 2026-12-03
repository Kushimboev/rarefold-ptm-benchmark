<!-- Decision rules, dated as fixed in the version-controlled plan. Rules without a mark were written before the
     corresponding number existed; rules marked POST HOC were added afterwards and say what prompted them; corrections
     (TUZATISH) state whether they preceded the runs. Table S10 of the Supporting Information lists the same rules,
     in English, with their outcomes. The plan was kept in Uzbek. -->

## §5 Qaror qoidalari (natijadan OLDIN yozildi, 2026-11-21)
- **R1 (dataset GO):** filtrdan keyin hold-out'da ≥ 150 yozuv → GO. 100–150 → rezolyutsiyani 2.5 Å ga kengaytirish.
  < 100 → benchmark NO-GO, case-study formatiga o'tiladi.
- **R1b (juftlik GO):** ≥ 40 "matched pair" topilsa → juftlik tahlili maqolaning asosiy figurasi bo'ladi.
- **R2 (model foydasi):** modifikatsiyalangan yon zanjir RMSD'si trivial baseline'dan **≥ 0.3 Å** yaxshi bo'lmasa →
  "model NCAA uchun qo'shimcha qiymat bermaydi" — bu **asosiy natija** bo'lib yoziladi.
- **R2c (uch mos yozuv chizig'i — bashoratdan OLDIN yozildi, 2026-11-21, hali hech qanday model ishlamagan):**
  model uchta o'lchangan chiziqqa nisbatan baholanadi (hammasi eksperimentdan, modelsiz):
  **[1] modelsiz baseline** (modal rotamer 2.94 Å / medoid 2.26 Å) · **[2] oracle** (kutubxonadagi eng
  yaxshi a'zo, 0.70 Å) · **[3] shovqin poli** (0.53 Å). Hukm:
  · model ≥ [1] ⇒ "model NCAA geometriyasini bilmaydi, taxmin qilyapti" (R2 bilan bir xil xulosa);
  · [1] va [2] orasida ⇒ "model qisman tanlaydi" — qancha yo'lni bosganini % bilan yoziladi;
  · model ≈ [2] yoki undan yaxshi ⇒ "model haqiqatan geometriya hisoblayapti".
  **Nega bu muhim:** oracle (0.70 Å) shovqin poliga (0.53 Å) juda yaqin ⇒ rotamer kutubxonasida
  deyarli doim to'g'riga yaqin konformatsiya **BOR**, modelsiz usul esa uni **tanlay olmaydi**
  (χ₁ 30° ichida: oracle 88 %, modal 49 %, medoid 39 %). Demak benchmarkning haqiqiy savoli —
  "model to'g'ri rotamerni **tanlay oladimi**?", "kutubxonada bormi?" emas. Shu ramka maqolaning o'qi.
- **R5 (Δ signal hukmi — o'lchovdan OLDIN yozildi, bajarildi 2026-11-21):** matched-pair figurasi
  faqat eksperimental Δ shovqin polidan **≥ 1.5×** katta bo'lsa asosiy figura bo'ladi.
  **HUKM: oksidlangan Cys/Met uchun nisbat 0.9× ⇒ SIGNAL YO'Q** (§10). Figurani asosiydan
  **yordamchi nazoratga** tushirildi; maqolaning o'qi R2c ga ko'chdi.
- **R5b (MAJBURIY FILTR, o'lchovdan oldin yozildi):** har qanday juftlik tahlilida juftlik faqat
  **backbone oynasi mos kelganda** (±5 qoldiq, bb RMSD ≤ 0.5 Å) strukturaviy taqqoslanadigan deb
  olinadi; shovqin poli ham aynan shu filtr bilan qayta hisoblanadi. Filtrsiz fosfo guruhida
  3.24 Å "signal" ko'ringan edi — u **artefakt** bo'lib chiqdi (peptid-kompleks vs butun oqsil).
- **R6 (hal qiluvchi metrika — bashorat natijalari TAHLIL QILINISHIDAN OLDIN yozildi, 2026-11-21):**
  R5 natijasidan kelib chiqib, modelning PTM ni "bilishi" ota atomlarning siljishida emas,
  **qo'shilgan atomlarda** o'lchanadi. Shuning uchun har bashorat uchun RMSD **ikkiga ajratiladi**:
  **(a) ota atomlar** (kanonik qoldiqda ham bor atomlar — masalan CSO uchun CB, SG) va
  **(b) qo'shilgan atomlar** (modifikatsiya olib kelgan atomlar — CSO uchun OD).
  **(b) — hal qiluvchi.** Mantiq: eksperimentda ota atomlar WT va modifikatsiyalangan holatda bir
  joyda (R5), demak kanonik qoldiqni bashorat qilgan model ham (a) da to'g'ri chiqadi — (a) model
  modifikatsiyani bilishini **ajratib bera olmaydi**. Hukm:
  · (b) shovqin poli ichida ⇒ "model modifikatsiya geometriyasini to'g'ri qo'yadi";
  · (b) katta, lekin `canon` bashoratidan farq qiladi ⇒ "model sezadi, lekin noto'g'ri joylaydi";
  · `mod` va `canon` bashoratlari (a) va (b) da ayni bir xil ⇒ **"model modifikatsiyani umuman sezmaydi"**.
- **R7 (uzunlik kesimi, natijadan oldin):** natijalar uzunlik bo'yicha bo'lib ham ko'rsatiladi
  (≤300 / 301–600 / >600 qoldiq). Sabab: AF2 uslubidagi modellar crop bilan o'qitiladi va uzun
  zanjirlarda aniqligi tushishi mumkin ⇒ "model PTM ni bilmaydi" degan xulosani uzunlik effektidan
  ajratish kerak. Bizning taqsimot: median 364 · p75 537 · p90 570 · max 952 · ≤300 bo'lgani 61 sayt.
  ⚠ RareFold kodida **qat'iy uzunlik chegarasi topilmadi** (tekshirildi: `256` faqat `msa_channel`).
- **R6a–R6d (qo'shilgan atomlar hukmi — tashqi taqrizdan, bashorat tahlilidan OLDIN, 2026-11-22):**
  barcha RMSD lar **qat'iy lokal** ramkada (nishon qoldiqning N, CA, C si) va **simmetriya-tuzatilgan**
  (kimyoviy ekvivalent atomlar bo'yicha minimal RMSD: CSD OD1↔OD2 · OCS OD1/2/3 · SEP/TPO/PTR O1P/2P/3P ·
  KCX OQ1↔OQ2 · M3L CM1/2/3). Busiz atom nomlari almashgan **to'g'ri** bashoratga 1.5–2.5 Å soxta xato yoziladi.
  · **R6a** median(RMSD_added) ≤ 1.5 × floor_added **va** ≤ min(modal_added, medoid_added) − 0.3 Å
    ⇒ "model qo'shilgan guruh geometriyasini eksperimental aniqlik chegarasida joylaydi".
  · **R6b** oraliqda ⇒ "modelsiz usuldan ustun, lekin eksperimental polga yetmaydi".
  · **R6c** ≥ min(modal_added, medoid_added) − 0.3 Å ⇒ "joylashtirishda qo'shimcha qiymat bermaydi".
  · **R6d** median(RMSD_parent(mod, canon)) < 0.25 Å ⇒ "modifikatsiya kiritilishi ota yon zanjir
    bashoratini sezilarli o'zgartirmaydi" (R5 bilan mos).
  ⚠ **R6 ning avvalgi matnida mantiqiy xato bor edi** (tashqi taqriz topdi): `canon` bashoratida
  qo'shilgan atomlar **yo'q**, ularni taqqoslab bo'lmaydi. `canon` vs `mod` **faqat ota atomlar**
  bo'yicha; joylashtirish esa **faqat qo'shilgan atomlar** bo'yicha.
- **R6e (alohida pol):** `floor_added` va `floor_parent` **alohida** o'lchanadi. Sabab: lokal ramkada
  CB deyarli qimirlamaydi (~0.05 Å) va umumiy RMSD ni sun'iy pasaytiradi; qo'shilgan atomlar esa
  backbone'dan uzoqroq, ya'ni eksperimentning o'zida ham tarqoqroq. `modal_added`, `medoid_added`,
  `oracle_added` ham alohida.
- **R3a/R3b (kalibratsiya — o'lchovdan oldin, 2026-11-22):**
  · **R3a** asosiy armda **va** eng katta bitta kod ichida alohida Spearman ρ(plDDT_mod, RMSD_added).
    |ρ| < 0.30 yoki p ≥ 0.05 ⇒ "plDDT qoldiq darajasidagi xatoni ajrata olmaydi".
    Kodlarni birlashtirish **taqiqlanadi** — kodlararo aralashtirish soxta korrelyatsiya beradi.
  · **R3b (token-jarima testi, `canon` nazorati bilan):** faqat to'g'ri joylashtirilgan saytlarda
    (RMSD_added ≤ 1.5 × floor_added) ΔplDDT = plDDT_canon − plDDT_mod qaraladi. median(ΔplDDT) > 15 ball
    **va** |ρ(ΔplDDT, RMSD_added)| < 0.30 ⇒ "plDDT pasayishi geometrik xato signali emas, balki
    tizimli nokanonik-token jarimasi". Bu "plDDT shunchaki g'ayrioddiy token uchun past" e'tiroziga javob.
- **R7 (uzunlik — FILTR EMAS, QATLAM; 2026-11-22 da qayta yozildi):** mualliflarning o'z bayonoti
  (RareFoldGPCR preprinti, 3-bet): *"RareFold, originally trained on proteins limited to 256 residues,
  has limited performance on larger structures such as GPCRs."* ⇒ natijalar **≤256 / 257–600 / >600**
  qatlamlarida beriladi. ⚠ Lekin ≤256 **filtr qilinmaydi**: bu RareFold ning o'z cheklovi, Boltz-2 da
  yo'q; butun tadqiqotni unga bo'ysundirish bitta modelning kamchiligiga moslashish bo'lardi.
  Asosiy taqqoslash to'liq to'plamda, ≤256 esa "RareFold o'z rejimida" qatlami sifatida.
- **R8 (leakage — UCH HOLAT, ikki emas; 2026-11-22):** har sayt `clean` / `seen` / `unknown`.
  `seen` = aynan shu modifikatsiya shu UniProt saytda cutoff'dan oldin PDB da bor.
  `unknown` = UniProt mapping yo'q ⇒ **aniqlab bo'lmaydi**, asosiy to'plamga **kirmaydi**.
  ⚠ Dastlab `clean = (seen == 0)` edi va mapping yo'q bo'lganlar avtomatik "toza" bo'lib qolardi —
  bu asosiy to'plamni soxta kattalashtirardi (masalan HYP: 167 qoldiq, lekin ular **6 ta kollagen
  peptididan**, median uzunlik 26, UniProt mapping yo'q). Tuzatildi.
- **R9 (mustaqillik):** hamma statistika **unikal UniProt sayt** bo'yicha hisoblanadi, qoldiq soni
  bo'yicha emas. Qoldiq soni aldaydi: bir xil sayt ko'p nusxada bo'lishi mumkin (HYP 167 → ~6).
- **R10 (SASA kesimi — MAJBURIY, tashqi taqrizdan 2026-11-22, o'lchovdan oldin):** har sayt
  **ko'milgan** (RSA < 20 %) yoki **sirtda** deb belgilanadi va natijalar shu kesimda beriladi.
  **Nega majburiy:** sirtdagi modifikatsiyaning eritmada bitta aniq rotameri **yo'q**; kristalldagi
  holatini ko'pincha qo'shni simmetrik molekula belgilaydi, va yakka zanjirni bashorat qilayotgan
  model buni **tamoyil jihatidan** bila olmaydi. SASA siz "model 1.8 Å xato qildi" desak, taqrizchi
  haqli ravishda *"siz modelni kristallashish artefaktini topa olmaganlikda ayblayapsiz"* deydi.
  Asosiy da'vo **ko'milgan** saytlarda quriladi; sirtdagilar alohida qatlam va ularda yuqori xato
  model kamchiligi deb **talqin qilinmaydi**.
  ⚠ Cheklov: SASA asimmetrik birlik modeli ustida hisoblanadi, kristall qo'shnilari kirmaydi —
  bu Methods'da aytiladi, to'liq kristall-kontakt tahlili preprintdan keyin.
- **R11 (kimyoviy sinf va makro-o'rtacha — 2026-11-22):** "oksidlangan Cys" bir jinsli **emas**:
  `oxidation` CSO (sulfen) · CSD (sulfin) · OCS (sulfon) · MHO (Met sulfoksid) — haqiqiy oksidlanish;
  `adduct` CME · YCM · CAS · CAF — **bufer/reagent qo'shilmasi** (CME = β-merkaptoetanol!);
  `persulfide` CSS. Ularni bitta qozonda medianlash noto'g'ri. Natijalar **sinf bo'yicha** va
  **kod bo'yicha makro-o'rtacha** beriladi (kodlar teng vaznda), aks holda eng ko'p sonli kod
  qolganlarini yutib yuboradi. Asosiy biologik da'vo faqat `oxidation` sinfida.
- **R12 (uzunlik kesimi KOD ICHIDA — R7 ga qo'shimcha):** uzunlik PTM kimyosi bilan chalkashgan
  (MLY ning 0/32 tasi ≤256, LLP 0/17). Shuning uchun ≤256 vs >256 taqqoslovi **bitta kod ichida**
  o'tkaziladi (masalan faqat CSO da), aks holda "uzunlik effekti" aslida "kod effekti" bo'lib chiqadi.
- **R13 (R5 ning cheklovi — omon qolish tarafkashligi, MAJBURIY formulirovka):** R5 xulosasi
  *"PTM ota atomlarni shovqindan ortiq siljitmaydi"* **faqat** quyidagi juftliklar uchun to'g'ri:
  (a) kristallasha olgan, (b) okkupantlik 1.0, (c) R5b backbone filtridan o'tgan.
  ⚠ Fosfo juftliklarining **75 % i aynan shu filtrda tushib qoldi.** Agar modifikatsiya lokal
  ochilish yoki katta konformatsion siljish bersa, u bizning datasetimizga **umuman kirmaydi**.
  ⇒ Maqolada **hech qachon** "tabiatda PTM ota atomlarni siljitmaydi" deb yozilmaydi; faqat
  *"tartibli, yuqori rezolyutsiyali va lokal backbone'i o'zgarmagan kristall juftliklarda"* deb cheklanadi.
- **R6 ZINAPOYASI — YAKUNIY (tashqi taqriz #4, 2026-11-22, model natijasidan OLDIN qotirildi).**
  Normallashtirilgan **yopish ko'rsatkichi**: `S = (modal_added − model_added) / (modal_added − oracle_added)`.
  Oksidlanish sinfi uchun o'lchangan chiziqlar: `floor_added` **0.30** · `oracle_added` **0.41** ·
  `medoid_added` **2.89** · `modal_added` **3.58** Å.
  · **R6a (eksperimental chegara):** median ≤ 1.5 × floor_added (**≤ 0.45 Å**) ⇒ "eksperimental
    shovqin poli darajasida aniq".
  · **R6b-strong (amaliy aniq):** 1.5×floor < median ≤ 2.0 × oracle_added (**0.45–0.82 Å**) **va S ≥ 0.85**
    ⇒ "to'g'ri rotamer tanlangan, amaliy jihatdan yaroqli, sub-angstrem aniqlikda biroz ortda".
  · **R6b-weak (qisman tanlash):** 2.0×oracle < median < modal_added − 0.3 (**0.82–3.28 Å**)
    ⇒ "modelsiz usuldan ustun, lekin ishonchli rotamer tanlamaydi".
  · **R6c (muvaffaqiyatsizlik):** median ≥ modal_added − 0.3 (**≥ 3.28 Å**) ⇒ "qo'shimcha qiymat bermaydi".
  Baseline sifatida **`modal_added`** ishlatiladi (standart va konservativ); `medoid_added` preprintdan
  chiqariladi, faqat Supplementary'da qoladi.
- **R15 (median ko'r nuqtasi — halokatli xatolar ulushi):** median yonida **har doim ikki foiz**
  beriladi: **muvaffaqiyat ulushi** = % (RMSD_added ≤ 1.5 × floor_added) va **halokatli xato ulushi**
  = % (RMSD_added > 2.0 Å). Sabab: model medianasi 0.42 Å bo'lib, ayni paytda saytlarning 25 % ida
  butunlay noto'g'ri rotamer tanlashi mumkin — median buni yashiradi. Alohida figura emas,
  asosiy jadvalga ikki ustun.
- **R14 (ko'milganlik ↔ tarqoqlik — BAJARILDI, natija IKKI TOMONLAMA):**
  · **R14a o'tdi:** n ≥ 10 juftli 16 kod bo'yicha median(RSA) vs `floor_added` Spearman
    **ρ = 0.594, p = 0.0057** (chegara ρ ≥ 0.50, p < 0.01 — o'lchovdan oldin yozilgan).
  · **R14b O'TMADI:** bitta kod ichidagi nazorat (kimyoviy uzunlik effektini chiqarish uchun):
    CSO da ko'milgan **0.61** vs sirtda **0.23** Å — **teskari yo'nalish**, n = 3/3 (juda kam);
    MLY da esa kutilgandek 0.23 vs 0.41 = 1.81×.
  ⇒ **HUKM:** kodlararo bog'liqlik bor, lekin **sababiy da'vo qilinmaydi** — ρ = 0.594 kimyoviy
  uzunlikdan kelayotgan bo'lishi mumkin va bitta kod ichidagi nazorat buni tasdiqlamadi
  (CSO da kuchsiz quvvat). Maqolada: *"sirtga ochiqlik kodlararo tarqoqlik bilan bog'liq
  (ρ = 0.59); bitta kod ichidagi nazorat quvvat yetishmasligi sababli hal qilmadi"*.
  ⚠ Bu — oldindan qotirilgan chegara ishlagan holat: natija kutilganidan zaif chiqdi va biz uni
  **kuchaytirib yozmaymiz**.
- **R16 (nishon qoldiqni MAJBURIY tekshirish — run paytida, 2026-11-22):** har sayt uchun model
  kirishidagi nishon pozitsiyasida kutilgan modifikatsiya kodi **bor-yo'qligi** tekshiriladi;
  o'tmagani tahlildan chiqariladi (`scripts/p2j_verify_targets.py` → `benchmark/target_verify.tsv`).
  **Nega:** to'liq hold-out ga kengayishda (p2e → p2i) dastlabki quvurdagi qoldiq-nomi tekshiruvi
  (`p0c_verify`) **tushib qolgan edi**. 202 saytdan **26 tasi** yaroqsiz chiqdi:
  · **12 ta** — `X` (49 harfli alifboda yo'q qoldiq zanjirda);
  · **14 ta** — nishon pozitsiyasida kutilgan kod **yo'q**: raqamlash siljishi (9rag C da 6 ta SEP
    o'rnida LYS/SER/ILE/ASP/GLU), entity ketma-ketligi ota-qoldiqni ko'rsatishi (atomlar YCM, poly_seq CYS),
    yoki zanjirlar o'rtasida kodlar almashishi (9ih9 da CSO↔CME).
  ⚠ **Eng xavflisi:** bir NCAA li zanjirda bu **xato bermaydi** — `mod` bashorati jim ravishda
  kanonik yoki butunlay boshqa qoldiq bo'lib qolardi va natija soxta chiqardi. Xato faqat ko'p
  NCAA li zanjirlarda `IndexError` sifatida ko'rindi, ya'ni uni **run bo'lmasa topib bo'lmasdi**.
  **Yaroqli sayt:** oksidlanish 42 → **37** · fosfo 31 → **23** · metil 78 → **77** · boshqa 51 → 39.
- **R17 (ATOM TO'LIQLIGI — tahlildan oldin, 2026-11-22; Boltz-2 pilotida topildi):** har bashorat
  uchun modifikatsiyaning **qancha atomi qurilgani** o'lchanadi va hisobot qilinadi: `n_atom_pred /
  n_atom_ccd` kod bo'yicha. Bu RMSD dan **oldingi** savol — model modifikatsiya atomlarini
  umuman quradimi?
  **Nega:** Boltz-2 pilotida **OCS da `OD2` atomi qurilmadi** (ikki saytda ham; CCD'da OD1/OD2/OD3
  bor, eksperimentda ham uchalasi bor). CSD 8/8 va MHO 9/9 to'liq ⇒ naqsh **kod-spetsifik**,
  tasodifiy emas. Agar buni o'lchamasak, RMSD jim ravishda faqat mavjud atomlar bo'yicha
  hisoblanib, "model yaxshi joylashtirdi" degan soxta natija chiqardi.
  **Qoida:** (a) to'liqlik har model × kod uchun jadvalda beriladi; (b) RMSD_added mavjud
  atomlar kesishmasi bo'yicha hisoblanadi va **nechta atomdan nechtasi** ekani ko'rsatiladi;
  (c) to'liqlik < 100 % bo'lgan kodlarda RMSD **asosiy da'voga kiritilmaydi**, alohida aytiladi.
  ⚠ Pilot n kichik (2 OCS sayti) — to'liq run tasdiqlaydi.
- **R18 (BACKBONE DARVOZASI — MAJBURIY; natijani ko'rishdan OLDIN yozildi, 2026-11-22):**
  yon zanjir joylashuvi **faqat model backbone'ni to'g'ri qo'ygan saytlarda** baholanadi.
  Mezon: nishon atrofidagi **±5 qoldiqli oyna** uchun bashorat↔eksperiment backbone (N, CA, C)
  RMSD **≤ 1.0 Å**. O'tmagan saytlar tashlanmaydi — **alohida qatlam** sifatida hisobot qilinadi
  ("model bu tizimni umuman buklay olmadi").
  **Nega:** nazorat o'lchovi (canon bashorati vs eksperiment, global Cα RMSD) ikki tomonlama
  taqsimot ko'rsatdi — **0.55–1.73 Å** (model to'g'ri buklagan) va **18–40 Å** (umuman buklamagan).
  Eng yomoni `CSO_9qxq_A_997`, **1060 qoldiq** — RareFold ning 256 qoldiqli o'qitish rejimidan
  ancha uzoqda (§R7). Ikki holatni bitta medianaga qo'shish **ma'nosiz**: 39 Å xato bilan
  buklangan oqsilda yon zanjir RMSD si PTM haqida hech narsa aytmaydi.
  ⚠ Bu — R5b ning aynan analogi (u eksperimental juftliklar uchun edi, bu bashoratlar uchun).
  Birinchi tahlilda "model hamma sinfda yiqildi" degan manzara aynan shu aralashmadan kelib chiqqan.
  **Hisobot shakli:** har guruh uchun (a) darvozadan o'tgan sayt ulushi, (b) o'tganlarda R6 zinapoyasi,
  (c) o'tmaganlar uzunlik/leakage bo'yicha ajratilgan holda alohida.
- **R19 (GPU xotirasi — Methods uchun o'lchangan fakt, 2026-11-22):** RareFold inference xotirasi
  zanjir uzunligi bilan **keskin** o'sadi: ~300 qoldiqda **2.4 GB**, lekin **467 qoldiqda 12 GB
  karta OOM beradi** (`YCM_29to_B_41`, bitta allocation 1.13 GB so'ragan). ⇒ 12 GB kartalar
  ~400 qoldiqgacha, undan uzunlari 24 GB talab qiladi. `XLA_PYTHON_CLIENT_PREALLOCATE=false`
  majburiy — busiz `nvidia-smi` 18.5 GB ko'rsatadi va haqiqiy ehtiyojni yashiradi.
  Maqolaning reproducibility izohiga tushadi: mualliflar bu raqamlarni bermaydi.
- **R20 (Boltz-2 diffuziya namunalari sezgirligi — tashqi taqriz #5, 2026-11-22, O'LCHOVDAN OLDIN):**
  oksidlanish saytlarida `mod` bashorat `--diffusion_samples 5` bilan qayta yuritiladi (boshqa bayroqlar o'sha),
  5 namunadan Boltz'ning o'z tartibi bo'yicha eng yuqori confidence (`model_0`) olinadi.
  |median(RMSD_added, 5) − median(RMSD_added, 1)| **≥ 0.30 Å** ⇒ 5-namunali natija asosiy jadvalga o'tadi;
  **< 0.30 Å** ⇒ 1-namunali qoladi, 5-namuna "diffuziya namunalari soniga sezgir emas" tasdig'i sifatida beriladi.
- **R21 (Boltz-2 da sayt-darajasidagi yodlash — tashqi taqriz #5, 2026-11-22, O'LCHOVDAN OLDIN):** faqat Boltz-2 da
  (RareFold oddiy qoldiqlarda ham 2.06 Å ⇒ unda ma'nosiz). **n ≥ 20** ta tier-3-**seen** oksidlanish sayti (R16, R18 dan o'tgan),
  clean bilan bir xil quvur. Δ_mem = median(RMSD_added | clean) − median(RMSD_added | seen).
  **Δ_mem ≥ 0.50 Å va Mann–Whitney p < 0.05** ⇒ "Boltz-2 da sayt-darajasidagi PTM yodlash effekti bor";
  aks holda ⇒ "yodlash dalili topilmadi; qo'shilgan atom xatosi avval ko'rilgan saytlarda ham saqlanadi".
  ⚠ **Qo'shimcha (2026-11-22, o'lchovdan OLDIN):** hold-out'da mustaqil seen oksidlanish sayti **atigi 20 ta** (15 UniProt;
  57 qoldiqdan, `p7_seen_prep.py`). R18 dan keyin n < 20 bo'lsa, R21 hukm **bermaydi** — raqamlar faqat tavsifiy
  ("quvvat yetmaydi") beriladi; to'plam kengaytirilmaydi (boshqa kod sinflari qo'shilmaydi).
- **R22 (3-model: Chai-1, zaxira Protenix — tashqi taqriz 11b qo'shimchasi, 2026-11-22, O'LCHOVDAN OLDIN):**
  Sabab: PTM-spetsifik xato va jim ortiqcha ishonch hozir faqat bitta ishlaydigan modelda (Boltz-2) ko'rilgan; taqrizchi
  "bu Boltz-2 ning shaxsiy kamchiligi" deyishi mumkin. **Qamrov:** faqat 37 clean oksidlanish sayti (mod + canon),
  MSA pariteti (o'sha a3m), CCD kodlari, 1 namuna, monomer. Quvur o'sha: R16–R18, p5_analyse, p6b qo'shni-kanonik nazorat.
  · **R22a:** qo'shni kanonik yon zanjirlar ≤ 0.50 Å **va** median RMSD_added > 0.82 Å ⇒ "PTM-spetsifik bo'shliq all-atom
    diffuziyaning sinf muammosi". Median ≤ 0.82 Å **va** S ≥ 0.85 **va** Boltz-2 dan ≥ 0.50 Å yaxshi (UniProt darajasida
    Wilcoxon p < 0.05) ⇒ "model-spetsifik: all-atom diffuziya buni eplay oladi, Boltz-2 ortda". Boshqa holat ⇒ tavsifiy, hukmsiz.
  · **R22b:** halokatli (> 2 Å) xatolarning ≥ 50 % ida plDDT ≥ 70 **yoki** halokatli vs to'g'ri (≤ 1 Å) Mann–Whitney p ≥ 0.05
    ⇒ "jim ortiqcha ishonch ikki mustaqil all-atom modelda tasdiqlandi".
  · **R22c (vaqt chegarasi):** o'rnatish + 5 saytlik pilot 24 soat ichida toza o'tmasa (dependency/CCD/MSA) — to'xtatiladi,
    preprint 2 model bilan chiqadi. Hisob boshlanishi: 2026-11-22 17:35.
  **O'rniga kesildi:** Boltz-2 methyl/adduct/other bo'yicha alohida figuralar (faqat Supplementary jadval); RareFold bo'yicha
  qo'shimcha tekshiruvlar.
- **R23 (kalibratsiya: GLOBAL vs LOKAL — adabiyot tahlilidan, 2026-11-22, O'LCHOVDAN OLDIN; Shavkat tasdiqladi):**
  Sabab: RareFold maqolasi pLDDT ↔ NCAA RMSD ni **butun zanjir Cα bo'yicha global tekislashdan keyin** beradi
  (pLDDT 0–30 da >10 Å, 90–100 da ~2 Å) va bundan "ishonch xatoni ko'rsatadi" degan xulosa chiqadi. Bizning R3 esa lokal ramka +
  R18 darvozasi bilan |ρ| < 0.3. Ikki usul **bir xil saytlarda, bir xil pLDDT bilan** yonma-yon hisoblanadi:
  · **G (global):** butun zanjir Cα Kabsch → qo'shilgan atomlar RMSD (simmetriya-tuzatilgan), **hamma** saytlar (darvozasiz) — RareFold uslubi.
  · **G18:** xuddi G, lekin faqat R18 dan o'tgan saytlar.  · **L (lokal):** bizning R3 (lokal ramka, R18).
  Spearman ρ(pLDDT, RMSD): har model uchun (a) hamma kodlar birga — faqat RareFold maqolasi bilan solishtirish uchun, (b) n ≥ 10 bo'lgan har kod ichida.
  **Hukm:** ρ_G ≤ −0.30 (p < 0.05) **va** |ρ_L| < 0.30 **va** |ρ_G18| < 0.30 ⇒ "global kalibratsiya fold xatolaridan kelib chiqadi;
  muvaffaqiyatli buklangan saytlarda pLDDT modifikatsiya joylashuvini ajratmaydi". ρ_G18 ≤ −0.30 bo'lsa ⇒ hukm berilmaydi, farq tavsiflanadi.
  Natija qanday bo'lmasin hisobot qilinadi (Fig. 3 paneli).
- **R24 (kristall panjara qo'shnilari — Jacobson 2002 asosida, 2026-11-22, O'LCHOVDAN OLDIN; Shavkat tasdiqladi):**
  Har tahlil qilingan sayt uchun eksperimental strukturada nishon yon zanjiri atomlaridan (CB dan tashqari) **5 Å** ichidagi atomlar
  gemmi NeighborSearch bilan **simmetriya bilan** qidiriladi. "Panjara qo'shnisi" = simmetriya bilan hosil qilingan nusxa atomi
  (image ≠ identity), suv hisobga olinmaydi. (Ba'zilari biologik dimer bo'lishi mumkin — PISA siz ajratilmaydi, matnda aytiladi.)
  Bu R18 dan o'tgan saytlarda **har model uchun** qo'shilgan atomlar xatosini panjara-kontaktli vs kontaktsiz taqqoslaydi:
  · **R24a:** kontaktli median − kontaktsiz median **≥ 0.50 Å va Mann–Whitney p < 0.05** ⇒ "kristall muhiti model xatosiga hissa qo'shadi";
    aks holda ⇒ "model xatosi panjara kontaktlari bilan tushuntirilmaydi".
  · **R24b (mustahkamlik):** asosiy oksidlanish satri **har qanday kontakti bor saytlarsiz** (panjara + ligand + metall + boshqa zanjir)
    qayta hisoblanadi; R6 zinapoyasidagi pog'ona o'zgarmasa ⇒ "asosiy hukm kontekstga bog'liq emas".
- **R25 (shovqin poli: bir xil vs turli kristall panjarasi — Jacobson 2002, 2026-11-22, O'LCHOVDAN OLDIN):**
  Har pol juftligi: **bir xil panjara** = bir xil fazoviy guruh **va** a, b, c har biri 1 % ichida **va** burchaklar 1° ichida; aks holda
  **turli panjara**. floor_added (bb ≤ 0.5 Å, R5 darvozasi) sinf bo'yicha ikkala guruhda alohida.
  · Turli/bir xil median nisbati **≥ 1.5 va Mann–Whitney p < 0.05** ⇒ "kristall muhiti polni oshiradi" — asosiy chizg'ich o'zgarmaydi
    (hamma juftlar), lekin **bir xil panjara poli** qat'iyroq pol sifatida qo'shimcha qator bo'ladi (R6a qayta tekshiriladi).
  · Aks holda ⇒ "pol kristall panjarasiga sezgir emas".
- **R26 (ishonchning halokatli xatoni ajratishi + kanonik taqqoslov — ichki taqriz Science tavsiyasi, 2026-11-22, O'LCHOVDAN OLDIN):**
  R18 dan o'tgan saytlarda, har model uchun: AUROC((100 − pLDDT) → halokatli, ya'ni qo'shilgan atomlar RMSD > 2 Å), bootstrap 95 % CI
  (2 000 takror, UniProt bo'yicha klaster-bootstrap). **Kanonik taqqoslov:** o'sha saytlardagi ±8 qo'shni standart qoldiqlar uchun
  xuddi shu AUROC (yon zanjir RMSD > 2 Å, qoldiq pLDDT). Reliability diagram (pLDDT bin: <70, 70–80, 80–90, ≥90) — tavsifiy.
  **Hukm:** PTM AUROC ning CI yuqori chegarasi < 0.70 ⇒ "pLDDT modifikatsiyalangan qoldiqdagi halokatli xatoni ajratmaydi";
  qo'shimcha ravishda kanonik AUROC ≥ 0.70 **va** CI lar kesishmasa ⇒ "ishonchning ko'r nuqtasi aynan modifikatsiyalangan qoldiqqa xos".
  Kanonik AUROC ham < 0.70 bo'lsa ⇒ "ishonch yon zanjir darajasida umuman ma'lumot bermaydi" (PTM ga xos emas). To'liq run'dan keyin hisoblanadi.
- **R27 (4-model: AlphaFold 3 — ichki taqriz Science tavsiyasi; Shavkat AF3 shartlarini qabul qildi 2026-11-22; O'LCHOVDAN OLDIN):**
  **Qamrov va paritet R22 (Chai-1) bilan AYNAN bir xil:** 35 clean oksidlanish sayti, mod + canon, o'sha ColabFold a3m (`unpairedMsa`,
  query kanonik ketma-ketlik), `pairedMsa` bo'sh, shablonsiz, modifikatsiyalar `ptmType` (CCD) bilan, monomer, **1 seed, 1 diffuziya namunasi**
  (`--norun_data_pipeline`, MSA qidiruvi yo'q). Quvur o'sha: R16–R18, p5_analyse, p6b qo'shni-kanonik nazorat, R26 AUROC, R17 atom to'liqligi.
  · **R27a** = R22a chegaralari (qo'shni kanonik ≤ 0.50 Å va RMSD_added > 0.82 Å ⇒ sinf muammosi; ≤ 0.82 Å va S ≥ 0.85 va
    Boltz-2 dan ≥ 0.50 Å yaxshi, UniProt-darajali p < 0.05 ⇒ model-spetsifik).  · **R27b** = R22b (jim ortiqcha ishonch).
  · **R27c (vaqt chegarasi):** o'rnatish + 5 saytlik pilot 24 soatda toza o'tmasa — preprint 3 model bilan, AF3 revizion bosqichga.
  · **Litsenziya:** vaznlar loyiha daraxtidan tashqarida (`/home/md/rarefold_db/af3_params`), git va Drive zaxirasiga kirmaydi; natijalar
    "AlphaFold 3 output, AF3 Output Terms of Use" izohi bilan e'lon qilinadi. AF3 cutoff 2021-09-30 < hold-out 2025-07-01.
  · **4 modeldan ortiq qo'shilmaydi** (ichki taqriz Science: "4 tadan ortiq predictor qo'shmang").
- **R28 (fizik to'g'rilik / sterik to'qnashuv auditi — tashqi taqriz #6, Shavkat tasdiqladi 2026-11-23, O'LCHOVDAN OLDIN):**
  Har model, R18 dan o'tgan saytlar, `mod` bashorati: nishon qoldiqning **qo'shilgan atomlaridan** (vodorodsiz) **boshqa qoldiqlarning**
  og'ir atomlarigacha minimal masofa (bir xil raqamli qoldiq — RareFold ning A/B zanjirlaridagi nusxa ham — chiqariladi).
  **To'qnashuv = min masofa < 2.2 Å.** Asosiy ko'rsatkich: halokatli (RMSD_added > 2 Å) bashoratlardagi to'qnashuv ulushi.
  · **< 10 %** ⇒ "xatolar fizik jihatdan to'g'ri, lekin noto'g'ri tanlangan rotamerlar (konformatsion tanlov xatosi)";
  · **≥ 25 %** ⇒ "modellar qo'shilgan atomlarda fizik jihatdan imkonsiz to'qnashuvlar hosil qiladi"; oraliq ⇒ tavsifiy.
  Nazorat (tavsifiy): xuddi shu o'lchov eksperimental strukturada (o'sha saytlar) va to'g'ri (≤ 1 Å) bashoratlarda.
- **R29 (5 diffuziya namunasi — paritet; R20 hukmi o'zgargach, Shavkat qarori 2026-11-23, O'LCHOVDAN OLDIN):**
  Sabab: R17(c) to'g'ri qo'llangach R20 sharti bajarildi (Boltz-2 1→5 namuna Δ −0.47 Å ≥ 0.30) ⇒ Boltz-2 asosiy qatori 5-namunali bo'ladi;
  paritet uchun **Chai-1 va AlphaFold 3 ham** 35 clean oksidlanish saytida, faqat `mod`, **5 diffuziya namunasi**, seed 42, qolgan hamma
  narsa o'sha (o'sha a3m, shablonsiz, monomer; Chai `num_diffn_samples=5`; AF3 `--num_diffusion_samples=5`, modelSeeds [42]).
  **Tanlash (oldindan):** har model o'z ranjiri bo'yicha eng yuqori namunani oladi — Boltz `model_0`; Chai eng katta `aggregate_score`;
  AF3 yuqori darajadagi `<name>_model.cif` (eng katta `ranking_score`). Oracle-tanlash (5 tadan eng yaxshisi) **taqiqlanadi**.
  RareFold diffuziyasiz (deterministik) ⇒ o'zgarmaydi. `canon` bashoratlari 1-namunali qoladi (ota atomlar nazorat ustuni) — matnda aytiladi.
  **Asosiy jadval** (1-jadval, Fig 2 qo'shilgan atomlar va qo'shni kanonik yon zanjirlar `mod` bashoratidan, Fig 3, R26, R28): uch all-atom model
  uchun 5-namunali `mod`. 1-namunali natijalar to'liq Supplement'ga. R6 zinapoyasi, R17(c), R18, klaster-statistika — o'zgarmagan.
  **Aniqlik (2026-11-23 14:25, 5-namunali natija hali tahlil qilinmagan):** p6b qo'shni-kanonik nazorati va R26/Fig 3 kanonik qatori shu paytgacha
  `canon` bashoratidan o'lchangan edi. Asosiy jadvalda ular endi **o'sha 5-namunali `mod` bashoratining o'zida** o'lchanadi (±8 qoldiq,
  nishon chiqariladi; RareFold uchun ham `mod`, zanjir A) — PTM va kanonik qoldiq bitta tuzilmada, bitta namunada. Eski `canon`-asosli
  o'lchov (1 namuna) Supplement'da. "Ota atomlar, modifikatsiyasiz bashorat" ustuni va R6d — 1-namunali `canon` dan (o'zgarmaydi).
  Hukmlar (R22a/b, R27a/b, R28) 5-namunali natijada qayta beriladi; 1 vs 5 farqi har model uchun tavsifiy (R20 uslubida) hisobot qilinadi.
- **R30 (4 modelni BARCHA sinflarga kengaytirish — Shavkat roziligi 2026-11-23, O'LCHOVDAN OLDIN; taqrizchining "faqat 35 sayt / bitta sinf" e'tiroziga javob):**
  **Qamrov:** R16 dan o'tgan qolgan **139 sayt** (metil 76, fosfo 23, boshqa 24, addukt 13, persulfid 2, atsetil 1; altloc-B dagi 2 CSO yuritilmaydi).
  **Chai-1 va AlphaFold 3:** `mod` — 5 namuna (R29 bilan aynan bir xil, o'z ranjiri bo'yicha eng yuqori namuna); `canon` — 1 namuna (ota atomlar ustuni).
  **Boltz-2:** `mod` 5 namuna (`canon` 1-namunali allaqachon bor). RareFold — mavjud (deterministik). MSA, shablonsiz, monomer, seed 42 — o'zgarmaydi.
  Quvur o'zgarmaydi: R16–R18, R17(c) (model×kod bo'yicha), R6 zinapoyasi **har sinfning o'z** floor/oracle/modal chiziqlari bilan, klaster-statistika.
  **R30a (umumiylik hukmi):** n ≥ 10 R18-dan o'tgan sayti bor har oksidlanishdan boshqa sinf uchun (kutilgani: metil, boshqa; fosfo/addukt n ga qarab):
  agar **uchala all-atom modelda** qo'shni kanonik ≤ 0.50 Å **va** median RMSD_added > 2 × oracle_added (o'sha sinfniki) bo'lsa — "PTM-spetsifik bo'shliq";
  shunday sinflar soni ≥ 2 **va** hech bir sinfda uchala model ham ≤ 2 × oracle bo'lmasa ⇒ "bo'shliq PTM kimyolari bo'ylab umumiy".
  Aks holda ⇒ sinf bo'yicha tavsifiy, umumiylik da'vosi qilinmaydi. Asosiy biologik da'vo baribir oksidlanishda (R11).
  **R30a qo'shimchasi (tashqi taqriz 14-raund savoli; Shavkat tasdiqladi 2026-11-23 ~21:00; R30 natijalari HALI TAHLIL QILINMAGAN):** sinf baholanishi uchun
  R18 (va R17(c)) dan o'tgan saytlarda **≥ 5 mustaqil UniProt** bo'lishi shart; sinf medianasi (qo'shilgan atomlar va qo'shni kanonik) **UniProt-darajasida**
  hisoblanadi — avval har oqsil ichida sayt medianasi, keyin oqsillar bo'yicha median (har oqsil bir marta); sayt-darajasi tavsifiy beriladi.
  Sabab: metil 76 sayt / 9 UniProt; sayt soni mustaqillikni bildirmaydi (R9 bilan mos).
  **R30b:** R26 (AUROC) va R28 (to'qnashuv) barcha sinflar birgalikda va sinf bo'yicha, xuddi o'sha chegaralar bilan; pLDDT ≥ 90 dagi halokatli ulush PTM vs kanonik.
  **R30c (vaqt chegarasi):** 2026-11-25 00:00 gacha to'liq tugamasa — preprint oksidlanish (4 model) + barcha sinf (2 model) bilan chiqadi, R30 revizion bosqichga.
  **Kesilmaydi/qo'shilmaydi:** yangi saytlar, yangi modellar, rezolyutsiyani yumshatish (R1) — yo'q.
- **R31 (sampling vs ranking — tashqi taqriz 16-raund g'oyasi, Runs N' Poses Fig. 6 uslubi; Shavkat tasdiqladi 2026-11-23 ~22:10; O'LCHOVDAN OLDIN):**
  Uch all-atom model (Boltz-2, Chai-1, AF3), R29 ning 5 namunasi, **asosiy rejimdagi saytlar** (R17(c), R18 — top-ranked bashorat bo'yicha; sayt to'plami
  o'zgarmaydi). Har sayt uchun 5 namunaning har birida qo'shilgan atomlar RMSD (o'sha lokal ramka, simmetriya-tuzatilgan). **best-of-5 = minimal RMSD —
  faqat diagnostika ("oracle"), asosiy jadvalga kirmaydi** (R29 dagi taqiq o'z kuchida).
  **Asosiy ko'rsatkich:** top-ranked'da halokatli (> 2 Å) bo'lgan saytlar ichida, 5 namunadan kamida bittasi ≤ 1.0 Å bo'lganlar ulushi ("ranking bilan
  qutqarilardi"). **Hukm (har model, oksidlanish):** ≥ 50 % ⇒ "asosan RANKING muammosi — model to'g'ri rotamerni yaratadi, lekin noto'g'risini tanlaydi";
  ≤ 20 % ⇒ "asosan SAMPLING muammosi — to'g'ri rotamer umuman yaratilmaydi"; oraliq ⇒ aralash, tavsifiy. Halokatli sayt < 5 bo'lsa ⇒ hukm yo'q.
  Tavsifiy: top vs best-of-5 median va halokatli ulush; namunalar orasidagi tarqoqlik (max − min RMSD); R30 sinflari bo'yicha xuddi shu (hukmsiz).
- **R32 (metil sinfi: kimyoviy reduktiv metillash vs biologik metillash — tashqi taqriz 18-raund g'oyasi, mezon ichki taqriz tomonidan tuzatildi; Shavkat tasdiqladi
  2026-11-24; O'LCHOVDAN OLDIN, hech bir yozuv ochilmasdan):** To'plam — R30 asosiy rejimidagi metil sinfi saytlari (MLY, MLZ, M3L; kamida bitta all-atom
  modelda `main_ok`). Har sayt uchun uning **deponirlangan PDB yozuvi** (lokal mmCIF) tekshiriladi:
  (i) **Lys ulushi:** nishon zanjirida modellangan LYS + MLY + MLZ + M3L ichida metillanganlar (MLY + MLZ + M3L) ulushi **≥ 0.50** ⇒ kimyoviy belgi
  (reduktiv metillash deyarli barcha ochiq Lys ni dimetillaydi; biologik metillash saytga xos);
  (ii) **Matn:** mmCIF `_struct.title`, `_struct_keywords.text`, `_exptl_crystal_grow.pdbx_details`, `_citation.title` (va asosiy iqtibosning PubMed
  abstrakti, PMID bo'lsa) da regex `reductive(ly)?\s+(di)?methylat*` yoki `methylated\s+lysines?` ⇒ kimyoviy belgi;
  (iii) **UniProt:** aynan shu pozitsiyada "Modified residue" xususiyati (…methyllysine) ⇒ biologik belgi.
  **Sayt yorlig'i:** (i) yoki (ii) ⇒ KIMYOVIY (biologik annotatsiya bo'lsa ham — chunki shu yozuvdagi metillash kimyoviy; ziddiyatlar alohida sanaladi);
  aks holda (iii) ⇒ BIOLOGIK; aks holda ⇒ ANIQLANMAGAN. **UniProt yorlig'i:** saytlarining ≥ 50 % i KIMYOVIY ⇒ KIMYOVIY UniProt.
  **Hukm:** KIMYOVIY UniProt'lar ≥ 50 % ⇒ sinf matnda "chemically (reductively) dimethylated surface lysines" deb nomlanadi, metil bo'yicha biologik PTM
  da'vosi qilinmaydi; joylashtirish o'lchovi (R30 raqamlari) o'zgarmaydi — faqat talqin. < 50 % ⇒ aniq son (k/n UniProt) Results va Limitations da halol izoh.
  Tavsifiy (hukmsiz): KIMYOVIY vs boshqa saytlar bo'yicha qo'shilgan atomlar medianasi. 0 GPU. Skript `scripts/p24_r32_methyl_origin.py`.
- **R34 (χ-chuqurlikka moslangan kanonik nazorat — ichki taqriz 21-taqrizi, Major 1.1; Shavkat tasdiqladi 2026-11-25; O'LCHOVDAN OLDIN):**
  Sabab: hozirgi qo'shni-kanonik nazorat butun yon zanjir RMSD si (CB bilan; SER/CYS/THR/VAL ham kiradi), qo'shilgan atomlar esa yon zanjir uchida
  (CSO/CSD/OCS: δ, χ1+χ2; MHO: ε). To'plam — R29 asosiy bashoratlari, hozirgi qo'shni ta'rifi (±8, nishon chiqariladi, `main_ok`), lokal ramka,
  hozirgi simmetriya qoidalari. **Moslangan atomlar (δ+ = Cγ dan keyingi og'ir atomlar):** ARG CD NE CZ NH1 NH2 · ASN OD1 ND2 · ASP OD1 OD2 ·
  GLN CD OE1 NE2 · GLU CD OE1 OE2 · HIS ND1 CD2 CE1 NE2 · ILE CD1 · LEU CD1 CD2 · LYS CD CE NZ · MET SD CE · PHE CD1 CD2 CE1 CE2 CZ ·
  TRP CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2 · TYR CD1 CD2 CE1 CE2 CZ OH. Boshqa qoldiqlar (SER CYS THR VAL PRO GLY ALA) kirmaydi.
  · **R34a (oksidlanish, har all-atom model):** har sayt d = RMSD_added − median(δ+ RMSD, qo'shnilar). Median d, UniProt-klaster bootstrap (10 000) 95 % CI.
    CI quyi chegarasi **> 0** ⇒ "PTM-specific gap upheld against matched distal canonical atoms"; aks holda o'sha model uchun matndagi "PTM-specific"
    olib tashlanadi va "comparable to distal canonical atoms" deyiladi. RareFold — tavsifiy.
  · **R34b (kalibratsiya):** pLDDT ≥ 90 da halokatli (> 2 Å) ulush — qo'shilgan atomlar (sayt) vs δ+ kanonik atomlar (har qoldiq bitta nuqta, qoldiq
    pLDDT); nisbat UniProt-klaster bootstrap (2 000) 95 % CI bilan; oksidlanish va barcha sinflar. Abstract / Fig. 4B dagi "7–11×" o'rniga **shu moslangan
    nisbat** yoziladi (natija qanday bo'lsa ham); CI quyi chegarasi **≤ 1** ⇒ o'sha model/sinf uchun "more often" da'vosi olib tashlanadi.
  · **R34c (tavsifiy):** barcha sinflar bo'yicha δ+ qo'shni medianasi (UniProt-darajasida) Table 2 izohiga. Butun-yon-zanjir nazorati Supplement'da qoladi.
  0 GPU. Skript `scripts/p27_r34_matched_control.py`.
- **R35 (elektron zichlik — ichki taqriz 21-taqrizi, Major 2.1; Shavkat tasdiqladi 2026-11-25; O'LCHOVDAN OLDIN):** To'plam — asosiy oksidlanish saytlari
  (R18 + R17c, kamida bitta all-atom modelda `main_ok`). Xaritalar: PDBe 2mFo−DFc (`<id>.ccp4`) va mFo−DFc (`<id>_diff.ccp4`); σ = xaritaning to'liq
  elementar katakdagi RMS i; trilinear interpolyatsiya. ρ_dep — deposited qo'shilgan atomlar (konformer A, og'ir atomlar); ρ_pred — har modelning top-ranked
  bashoratidagi qo'shilgan atomlar, ±5 N/CA/C oynasi bo'yicha deposited ga superpozitsiya qilingan (metrikaning o'zi kabi).
  · **Reference qo'llab-quvvatlangan:** 2mFo−DFc o'rtachasi (deposited qo'shilgan atomlar) **≥ 1.0σ** va mFo−DFc minimumi **> −3.0σ**.
  · **Bashorat qo'llab-quvvatlangan (noaniq reference):** bashorat qilingan qo'shilgan atomlardan birida mFo−DFc **≥ +3.0σ** (modelda tushuntirilmagan
    zichlik). Tavsifiy: ρ_pred(2mFo−DFc), kontrast ρ_dep − ρ_pred, bashorat qilingan O dan 1.2 Å ichida modellangan suv bor-yo'qligi.
  · **R35a:** reference qo'llab-quvvatlanmagan saytlarsiz Table 1 medianlari (sezgirlik, Supplement).
  · **R35b (hukm, uchala all-atom modelning halokatli joylashuvlari):** ≥ 75 % "reference qo'llab-quvvatlangan va bashorat qo'llab-quvvatlanmagan" ⇒
    "density supports the deposited rotamer" (3.2 dagi jumla dalil bilan qoladi); ≥ 25 % "bashorat qo'llab-quvvatlangan" ⇒ "ambiguous reference" — matn
    yumshatiladi va o'sha saytlarsiz qayta hisob asosiy matnga chiqadi; oraliq ⇒ tavsifiy. Xarita yo'q saytlar alohida sanaladi.
  0 GPU. Skript `scripts/p28_r35_density.py`.
- **R36 (atom darajasidagi pLDDT — ichki taqriz 21-taqrizi, Minor 1.4; Shavkat tasdiqladi 2026-11-25; O'LCHOVDAN OLDIN):** Faqat chiqishida qo'shilgan atomlar
  uchun alohida pLDDT beradigan modellar (AF3 tasdiqlangan; Chai-1/Boltz-2 fayllari tekshiriladi, qoldiq qiymati takrorlansa — kiritilmaydi).
  Ko'rsatkich: qo'shilgan atomlar pLDDT o'rtachasi. Tavsifiy: oksidlanish va barcha sinflarda added-atom pLDDT ≥ 90 dagi halokatli ulush; AUROC
  (100 − pLDDT → halokatli), UniProt-klaster bootstrap (2 000); CSO ichida Spearman ρ. **Hukm:** barcha sinflar AUROC CI quyi chegarasi **≥ 0.70** ⇒
  Discussion'da "added-atom pLDDT as a warning" tavsiyasi; halokatli joylashuvlarning **≥ 50 %** ida added-atom pLDDT ≥ 90 ⇒ "atom-level confidence
  also fails". 0 GPU. Skript `scripts/p29_r36_atom_plddt.py`.
- **R37 (ko'p seed — ichki taqriz 21-taqrizi, Major 1.2; Shavkat tasdiqladi 2026-11-25; O'LCHOVDAN OLDIN):** R29 dagi 35 toza oksidlanish sayti, faqat `mod`,
  Boltz-2 / Chai-1 / AF3, **qo'shimcha seed 1, 2, 3, 4** × 5 diffuziya namunasi (seed 42 bilan jami 25 namuna); boshqa hamma narsa R29 bilan bir xil
  (o'sha a3m, shablonsiz, monomer, versiyalar, Boltz `--use_potentials`). **Hukm (R31 25 namunada):** seed-42 top-ranked halokatli saytlardan har qaysi
  25 namunadan biri ≤ 1.0 Å bo'lgan ulush **≤ 20 %** ⇒ "sampling problem across seeds" (Abstract'dagi da'vo qoladi); **≥ 50 %** ⇒ "ranking problem"
  (Abstract o'zgaradi); oraliq ⇒ "within the samples of one seed" ifodasi. Tavsifiy: 25 namuna ichida modelning o'z bahosi bo'yicha top namuna
  (Supplement); asosiy jadval o'zgarmaydi (R29). Chiqish `benchmark/run_<model>_seeds/`. Skript `scripts/p30_r37_seeds.py`.
- **R38 (oksidlanishning biologik kelib chiqishi, faqat tavsifiy — ichki taqriz 21-taqrizi, 3.2; Shavkat tasdiqladi 2026-11-25; O'LCHOVDAN OLDIN):**
  25 oksidlanish UniProt'i: aynan shu pozitsiyada UniProt "Modified residue" (sulfenic/sulfinic/sulfonic acid, methionine sulfoxide) va uning dalil kodi.
  PDB dan olinmagan (ECO:0007829 / ECO:0007744 emas) dalilli oqsillar soni k/25 Limitations'ga yoziladi. Hukm yo'q. 0 GPU.
- **R39 (metionin sulfoksid konfiguratsiyasi, faqat tavsifiy — 2026-11-25, O'LCHOVDAN OLDIN; turtki: Fig. 3C uchun MHO 9UBF A:67 tanlanganda
  bitta saytda AF3 va Boltz-2 da xirallik belgisi teskari ekani ko'rindi — bu bitta sayt post hoc kuzatuv sifatida belgilanadi):**
  Barcha MHO saytlari (oksidlanish to'plami, har modelning asosiy top-ranked bashorati, R18 + R17c). Oltingugurt konfiguratsiyasi = imzoli hajm
  V = (CG − SD) · ((CE − SD) × (OD1 − SD)) belgisi; |V| < 1.0 Å³ ⇒ "aniqlanmagan". Har model uchun: kristall bilan bir xil / teskari / aniqlanmagan soni
  (k/n) va teskari konfiguratsiyali saytlarning qo'shilgan atom RMSD si. Hukm yo'q (n kichik); natija Results 3.2 / Fig. 3C izohida tavsifiy beriladi.
  Qo'shimcha: CCD MHO ideal koordinatalaridagi konfiguratsiya va deposited saytlarning unga mosligi (tavsifiy). 0 GPU. Skript `scripts/p34_r39_mho_config.py`.
- **R3 (ishonch kalibratsiyasi):** ishonch ↔ RMSD Spearman |ρ| < 0.3 → "NCAA uchun ishonch ma'lumot bermaydi".
- **R4 (MD ko'prigi):** ≥ 8 tizimda bashorat o'zgarishi ↔ MD ΔΔG korrelyatsiyasi |ρ| < 0.3 → "MD o'rnini bosmaydi".
- Hamma raqam **avval skript bilan**, keyin matnga; har jadval o'z `.csv` siga bog'lanadi.

- **R18 amalga oshirilishi tuzatildi (2026-12-02, tashqi taqrizdan keyin; qoida matni o'zgarmadi):** darvoza baholanadigan bashorat bo'yicha
  hisoblanadi (avval canon bashorat bo'yicha hisoblangan edi). Oksidlanish saytlari (baholanadigan / canon): RareFold 28/29, Boltz-2 32/32, Chai-1 34/33, AF3 33/33.
- **R40 (POST HOC, 2026-12-02, tashqi taqrizdan keyin):** 176 hold-out sayt uchun har modelning o'z o'quv cut-off'i bo'yicha leakage — o'sha UniProt
  (SIFTS) va ≥ 30 % identlikdagi gomolog (RCSB sequence search); natijalar oqsil yangiligi bo'yicha qatlamlanadi. Hukm bermaydi, faqat tavsiflaydi.
- **R41 (POST HOC, 2026-12-02):** muqobil konformerli oksidlanish saytlari har bir modifikatsiyalangan konformerga nisbatan baholanadi; minimum beriladi.
- **R42 (POST HOC, 2026-12-02):** R34 ishonch tahlili sinf bo'yicha, metil-lizinsiz va har oqsil bir marta sanalib; kanonik nazorat kimyo bo'yicha;
  modifikatsiyalangan bashoratda ota atomlar siljishi; kontaktlar. Oldindan yozilgan R34 hukmlarini o'zgartirmaydi.
- **R43 (POST HOC, 2026-12-02, yakuniy qoralamaning mustaqil o'qilishidan keyin; hukm bermaydi, faqat tavsiflaydi):** oksidlanish saytlari kontakt turi
  bo'yicha (ligand, metall yoki boshqa zanjir; faqat panjara; kontaktsiz); ishonch tahlilida Lys va δ-pozitsiya kanonik atomlari solishtirgich sifatida;
  halokatli saytlarda all-atom modellar orasidagi moslik; LLP kofaktorining kovalent geometriyasi (bog' uzunliklari, ideal CCD ga nisbatan). Skriptlar
  `p42_r42_review_strata.py` (kontakt va solishtirgichlar) va `p45_r43_llp_geometry.py`. Oldindan yozilgan hukmlarni o'zgartirmaydi.
- **R44 (OLDINDAN, 2026-12-03, run'dan oldin — mustaqil takrorlash to'plami; Shavkat tasdiqladi):** asosiy to'plam (relize ≥ 2025-07-01, 176 sayt) va uning
  hukmlari o'zgarmaydi. **Takrorlash to'plami:** X-ray ≤ 2.0 Å, relize 2023-07-01 … 2025-06-30, tier-3 toza 2023-07-01 ga nisbatan, (UniProt, pozitsiya, kod) bo'yicha
  eng yaxshi rezolyutsiyali vakil, asosiy to'plam kalitlari chiqariladi (218 vakil / 146 oqsil; oksidlanish 53 / 47, hammasi yangi oqsil); kirish tekshiruvi (p2j) bir xil.
  **Modellar:** Boltz-2, Chai-1, AF3 — asosiy bilan bir xil sozlamalar (5 namuna, seed 42, ColabFold MSA, shablonsiz, monomer, top-ranked). RareFold kirmaydi
  (o'z maqolasi: o'quv ≤ 2021-09-30, keyingi PDB — validatsiya). **Chizg'ichlar:** oracle/modal kutubxonasi 2023-07-01 dan oldingi strukturalardan; floor kod darajasida
  o'zgarmaydi; 2 × oracle shu to'plamning o'z oracle'idan. **Birlamchi hukm (oksidlanish):** qo'shnilar ≤ 0.50 Å VA UniProt-darajali qo'shilgan atom medianasi
  > 2 × oracle uchala modelda ⇒ "takrorlandi"; ≥ 1 modelda bajarilmasa ⇒ "takrorlanmadi"; < 10 tahlil qilinadigan oqsil yoki texnik nosozlik ⇒ "noaniq".
  **Ikkilamchi:** halokat ulushi (klaster-CI), boshqa sinflar (≥ 10 oqsil bo'lsa o'sha qoida), ishonch tahlili pooled — asosiy jadvallarni almashtirmaydi.
  **Pilot:** 10 sayt (6 oksidlanish, 2 metil, 2 other; seed bilan tasodifiy); faqat texnik mezonlar: ≥ 9/10 to'liq, 0 quvur xatosi, drift ≤ 0.05 Å, tahlil kodi
  v6 Table 1 ni aynan qaytaradi, jami ≤ 3 GPU-kun; pilot saytlari yakuniy to'plamga kiradi, ilmiy natijasiga qarab qaror qilinmaydi. Hujjat: `review/35`.
  Tashqi maslahatchi dizaynni mustaqil tekshiradi (preflight paytida); o'zgarish bo'lsa — run'dan oldin, sanali tuzatish sifatida.
- **R44a (TUZATISH, 2026-12-03, hech bir run va natijadan OLDIN; preflight + tashqi taqriz `review/37`; Shavkat B variantni tanladi):** R44 ning quyidagi bandlari
  almashtiriladi. (1) **Oyna:** relize 2024-01-02 … 2025-06-30 (Boltz-2 validatsiya to'plami 2023-06-01 … 2024-01-01, preprint A.1.5); tier-3 2024-01-02 ga nisbatan;
  vakil faqat oyna ichidan (yuqori chegara; avvalgi sanoqda 11 vakil oynadan tashqarida edi); asosiy to'plam kalitlari chiqariladi; faqat X-ray.
  (2) **Sinflar:** oksidlanish va LLP; boshqa sinflar yo'q. **Birlamchi:** CSO+CSD (+MHO bo'lsa) — uch model bir xil saytlarda. OCS — alohida ikkilamchi qatlam
  (uch kislorod simmetrik ⇒ χ1 to'g'ri bo'lsa > 2 Å deyarli imkonsiz; Boltz-2 OD2 ni tashlaydi). LLP — ikkilamchi (v6 'other' qoidasi bilan).
  (3) **Birlamchi hukm (CSO+CSD, har all-atom model):** (i) R34a: d = qo'shilgan atom RMSD − qo'shni distal (δ+) median, UniProt-klaster bootstrap 95 % CI pastki
  chegarasi > 0; (ii) v6 qoidasi: qo'shnilar ≤ 0.50 Å VA UniProt-darajali qo'shilgan atom medianasi > 2 × oracle (oracle 2024-01-02 dan oldingi kutubxonadan).
  Uchala modelda (i) va (ii) ⇒ "takrorlandi"; (i) uchalasida, (ii) ≥ 1 modelda yo'q ⇒ "qisman"; (i) ≥ 1 modelda yo'q ⇒ "takrorlanmadi";
  biror modelda < 10 tahlil qilinadigan oqsil ⇒ "noaniq". (4) **Kirish:** p2j o'zgarmaydi (asosiy bilan paritet). (5) **GPU:** MSA qayta so'rovi saqlangan a3m bilan
  bayt-ma-bayt bir xil; versiyalar bir xil (Table S1); Boltz-2 va AF3 bir xil GPU'da bit-ma-bit takrorlanadi, Chai-1 0.6.1 takrorlanmaydi (bir xil GPU'da namuna
  tanlovi o'zgaradi, sayt darajasida ≤ 0.39 Å) ⇒ har model bitta karta turida; ≤ 0.05 Å drift mezoni shu o'lchov bilan almashtirildi. (6) **GPU-siz nazoratlar
  (tavsifiy):** zichlik (R35), kontaktlar (R43), oqsil yangiligi (R40), altloc (R41). (7) **Pilot:** 10 sayt (8 oksidlanish, 2 LLP); texnik mezonlar: ≥ 9/10 to'liq,
  0 quvur xatosi, jami ≤ 1 GPU-kun. (8) **Hisobot qoidasi — TAKLIF, natijadan oldin Shavkat bilan kelishiladi:** yaxshi ⇒ "mustaqil to'plamda takrorlandi" bo'limi;
  yomon ⇒ yangi bo'lim yo'q, lekin da'vo torayadi va Limitations'da bir jumla; noaniq ⇒ bir jumla yoki hech narsa.
- **R44b (TUZATISH, 2026-12-03, to'liq run va har qanday natija ko'rilishidan OLDIN; pilot texnik tekshiruvi + 2-mustaqil tashqi taqriz `review/39`):**
  (1) **Census xatosi tuzatildi:** SIFTS, poly_seq va sayt zanjiri **auth_asym_id** bo'yicha (avval label asym — p2e dan meros; 7os5 da chain=A, auth=AAA ⇒ tier-3 o'tkazib
  yuborilgan). Natija: CSO_9g68_A_255 chiqdi (Q2K0Z2:249 CSO 2021 da), 8oih (+5 CSD), LLP_8kdk zanjiri D. Altloc QC (`scripts/p48_r44_site_qc.py`): OCS_8qjz_A_12,
  CSO_9ixc_B_86 — modifikatsiya faqat B/C konformerda ⇒ run'dan oldin chiqarildi (p5 baribir tashlaydi). **Yakuniy: 61 sayt — CSO+CSD 30 sayt / 23 oqsil, OCS 9, LLP 22.**
  Pilot saytlari (9 ta qoldi) yakuniy to'plamda. **Asosiy 176 da** shu xato 3 ta tier-3-ko'rilgan saytni kiritgan (SEP_9gg7_C_7 ← 5btv 2016, MLZ_8ye8_C_7 ← 3f9y 2008,
  CME_31df_A_91 ← 8ros 2025-01) — oksidlanish/LLP emas; asosiy to'plam muzlatilgan qoladi, v7 da og'ish + sezgirlik (ularsiz) sifatida yoziladi.
  (2) **Baholanadigan saytlar:** har model o'zining R18 darvozasi (R18_GATE=mod, bb_window_mod ≤ 1.0 Å) va R17 to'liqligidan o'tgan CSO+CSD saytlari (v6 Table 1 kabi).
  (3) **(i) R34a:** d = qo'shilgan atom RMSD − median(±8 qo'shni kanoniklarning distal δ+ RMSD); sayt-darajasidagi median(d), UniProt-klaster bootstrap 10 000, seed 0,
  95 % persentil (p27 bilan aynan); o'tadi ⇔ CI pastki chegarasi > 0. **(ii):** UniProt-darajali (ikki bosqichli) median — butun yon zanjirli kanonik qo'shnilar
  (p6b ta'rifi) ≤ 0.50 Å **VA** qo'shilgan atom > 2 × oracle_CSO+CSD; oracle_CSO+CSD = barcha tasdiqlangan R44 CSO+CSD saytlarining rmsd_oracle_added medianasi
  (p2a: P2A_CUTOFF=20240102, P2A_TARGETS=verified) — uzluksiz, modelga bog'liq emas; kod bo'yicha oracle yonida beriladi.
  (4) **Hukm:** uchala modelda (i) va (ii) ⇒ TAKRORLANDI; uchalasida (i), ≥ 1 modelda (ii) yo'q ⇒ QISMAN — A: qo'shnilar ≤ 0.50, lekin qo'shilgan ≤ 2×oracle;
  B: qo'shilgan > 2×oracle, lekin qo'shnilar > 0.50; AB: ikkalasi turli modellarda; ≥ 1 modelda (i) yo'q ⇒ TAKRORLANMADI (nechta model, (ii) holati bilan);
  biror modelda < 10 UniProt oqsil ⇒ NOANIQ.
  (5) **Sezgirlik (yonida, hukmni almashtirmaydi):** uch model umumiy kesishmasi; asosiy oksidlanish oqsillariga < 40 % identlik (Biopython PairwiseAligner global,
  BLOSUM62, ochish −10, uzaytirish −0.5; identik pozitsiyalar / qisqa zanjir uzunligi); faqat ko'milgan (RSA < 0.20); kontaktsiz; CSO va CSD alohida; qat'iy QC; altloc minimumi.
  (6) **Ikkilamchi:** LLP — LLP_9ijl_A_193 va LLP_9ive_A_193 (100 % bir xil ketma-ketlik) bitta oqsil; median, > 2 Å, qo'shnilar, clash (R28), kovalent geometriya
  (R43; p45 kristall qoldig'ini label_seq bo'yicha topishi tuzatiladi). OCS — model bo'yicha to'liqlik; Chai-1/AF3 median, > 2 Å, d.
  (7) **Tavsifiy nazoratlar:** R40 yangilik, kontaktlar (p12 mantig'i), zichlik (R35, CSO+CSD halokatlari; xaritasi yo'qlar sanaladi), altloc (R41).
  (8) **Birlashtirilgan (asosiy + R44) jadval alohida**, v6 jadvallarini almashtirmaydi: halokat ulushi CI, R34b ishonch nisbati, R36, R26.
  (9) Tahlil kodi `scripts/p47_r44_analyse.py` — natija ochilishidan OLDIN commit qilinadi va asosiy to'plamda (benchmark/) sinaladi.
  (10) Chai-1: texnik hisobotda o'quv 2021-01-12, baholash 2022-05-01…2023-01-12; keyingi validatsiya e'lon qilinmagan (release notes tekshirilmadi).
  (11) **Hisobot qoidasi:** taklif — simmetrik 4 natija (`review/39`): har holatda R44 jadvali Results yoki SI da; TAKRORLANDI ⇒ bo'lim + Abstract jumlasi;
  QISMAN ⇒ bo'lim, nima takrorlangani/takrorlanmagani; TAKRORLANMADI ⇒ bo'lim yoki SI + da'vo torayadi; NOANIQ ⇒ SI da qisqa. **Shavkat bilan natija ochilishidan
  oldin yakunlanadi.** (12) Apparat: Boltz-2 + AF3 — 4090; Chai-1 — 3090 (Dominator), uzun zanjirlar host-overflow ajratuvchi bilan Dominator'da.
