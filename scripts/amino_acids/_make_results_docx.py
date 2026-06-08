#!/usr/bin/env python3
# Purpose: Build the results DOCX document.
# Usage: see README.md.

from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

doc = Document()

for section in doc.sections:
    section.top_margin    = Cm(2.5)
    section.bottom_margin = Cm(2.5)
    section.left_margin   = Cm(3.0)
    section.right_margin  = Cm(2.5)

style = doc.styles['Normal']
style.font.name = 'Times New Roman'
style.font.size = Pt(12)

def h1(doc, text):
    p = doc.add_heading(text, level=1)
    for run in p.runs:
        run.font.name  = 'Times New Roman'
        run.font.bold  = True
        run.font.color.rgb = RGBColor(0, 0, 0)
        run.font.size  = Pt(12)
    p.paragraph_format.space_before = Pt(14)
    p.paragraph_format.space_after  = Pt(4)

def h2(doc, text):
    p = doc.add_heading(text, level=2)
    for run in p.runs:
        run.font.name  = 'Times New Roman'
        run.font.bold  = True
        run.font.color.rgb = RGBColor(0, 0, 0)
        run.font.size  = Pt(12)
    p.paragraph_format.space_before = Pt(10)
    p.paragraph_format.space_after  = Pt(3)

def para(doc, text):
    p = doc.add_paragraph(text)
    p.paragraph_format.alignment    = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after  = Pt(6)
    p.paragraph_format.first_line_indent = Cm(1.25)
    for run in p.runs:
        run.font.name = 'Times New Roman'
        run.font.size = Pt(12)
    return p

# ─────────────────────────────────────────────────────────────────────────────
# SEKCJA 1 — Profil log₁₀ osocze (Ryc. 1)
# ─────────────────────────────────────────────────────────────────────────────
h1(doc, "Eksploracyjny profil stężeń aminokwasów w osoczu (Ryc. 1)")

para(doc,
    "Rycina 1 przedstawia eksploracyjny profil stężeń aminokwasów w osoczu "
    "w trzech punktach pomiarowych: tygodniu 0 (wartość wyjściowa), tygodniu 4 "
    "i tygodniu 8. Ogólny kształt profilu był stabilny we wszystkich punktach "
    "czasowych, a linie dla poszczególnych tygodni przebiegały blisko siebie, "
    "co wskazuje na umiarkowane zmiany stężeń w trakcie interwencji."
)

para(doc,
    "W osoczu najwyższe stężenia wykazywały aminokwasy z grup alifatycznych "
    "i polarnych. Glutamina osiągała najwyższe wartości spośród wszystkich "
    "analitów (log\u2081\u2080 \u2248 2,78 we wszystkich tygodniach). Alanina "
    "(W0: 2,51; W4: 2,55; W8: 2,54), glicyna (ok. 2,39), walina (ok. 2,44), "
    "prolina (ok. 2,32) i leucyna (ok. 2,19) tworzyły charakterystyczny "
    "szeroki szpic w sektorze alifatycznym. Spośród aminokwasów zasadowych "
    "lizyna (ok. 2,23\u20132,25) i histydyna (ok. 1,93) wyróżniały się "
    "względnie wysokimi stężeniami."
)

para(doc,
    "Aminokwasy niestandardowe charakteryzowały się wyraźnie niższymi "
    "stężeniami. Najniższe wartości wykazywało GABA (log\u2081\u2080 \u2248 \u22120,74), "
    "a homoarginina i sarkozyna oscylowały w pobliżu 0,2. "
    "Widoczna tendencja wzrostowa w kolejnych tygodniach dotyczyła m.in. "
    "homoargininy (W0: 0,174 \u2192 W8: 0,224), tauryny (W0: 1,828 \u2192 W8: 1,867) "
    "oraz argininy (W0: 1,732 \u2192 W8: 1,776), natomiast ornityna wykazywała "
    "nieznaczny spadek (W0: 1,901 \u2192 W8: 1,865). "
    "Profil osocza cechował się szerokim zakresem dynamicznym — od \u22120,74 "
    "(GABA) do 2,78 (glutamina)."
)

# ─────────────────────────────────────────────────────────────────────────────
# SEKCJA 2 — Profil log₁₀ mocz (Ryc. 2)
# ─────────────────────────────────────────────────────────────────────────────
h1(doc, "Eksploracyjny profil stężeń aminokwasów w moczu (Ryc. 2)")

para(doc,
    "Rycina 2 przedstawia eksploracyjny profil aminokwasów w moczu w tygodniach "
    "0, 4 i 8. W porównaniu z osoczem profil moczu był wyraźnie bardziej "
    "spłaszczony, a bezwzględne stężenia niższe dla większości analitów. "
    "Kształt profilu był stabilny w czasie, przy czym niektóre aminokwasy "
    "wykazywały stopniowy wzrost wydalania między tygodniem 0 a tygodniem 8."
)

para(doc,
    "Najwyższe stężenia w moczu wykazywały histydyna (W0: 1,778; W4: 1,791; "
    "W8: 1,795) i glicyna (ok. 1,75) — wartości zbliżone do ich stężeń "
    "w osoczu. Tauryna wyróżniała się wyraźnym wzrostem wydalania w kolejnych "
    "tygodniach (W0: 1,836 \u2192 W4: 1,950 \u2192 W8: 1,983), osiągając "
    "w tygodniu 8 najwyższe stężenie spośród aminokwasów niestandardowych. "
    "Seryna (ok. 1,35) i glutamina (ok. 1,43) utrzymywały się na stabilnym "
    "poziomie przez cały okres obserwacji."
)

para(doc,
    "Aminokwasy rozgałęzione (walina, leucyna, izoleucyna) oraz arginina "
    "były wydalane w śladowych ilościach (log\u2081\u2080 < 0,5), co kontrastuje "
    "z ich wysokimi stężeniami w osoczu i świadczy o skutecznej reabsorpcji "
    "kanalikowej. Najniższe wartości wykazywały homoarginina "
    "(log\u2081\u2080 \u2248 \u22120,98) i sarkozyna (ok. \u22120,87). "
    "Subtelny wzrost wydalania beta-alaniny zaznaczał się wizualnie między "
    "tygodniem 0 (0,429) a tygodniem 8 (0,544), podobnie jak dla cytruliny "
    "(W0: \u22120,546 \u2192 W8: \u22120,501)."
)

# ─────────────────────────────────────────────────────────────────────────────
# SEKCJA 3 — Δlog₁₀ + statystyka (Ryc. 3)
# ─────────────────────────────────────────────────────────────────────────────
h1(doc, "Zmiany stężeń aminokwasów po 8 tygodniach suplementacji — "
        "wykres pajęczynowy \u0394log\u2081\u2080 (Ryc. 3)")

h2(doc, "Wyniki ogólne")
para(doc,
    "Rycina 3 przedstawia zmiany stężeń aminokwasów (\u0394log\u2081\u2080 = "
    "tydzień\u00a08 \u2212 tydzień\u00a00) w osoczu i moczu łącznie. "
    "Istotność zmian oceniono jednowariantowym testem Wilcoxona "
    "(H\u2080: \u0394 = 0; minimum 5 par obserwacji). Na rycinie stosowano "
    "następujące oznaczenia: \u00b7\u2009p < 0,1 (tendencja); *\u2009p < 0,05; "
    "**\u2009p < 0,01; ***\u2009p < 0,001."
)

h2(doc, "Osocze")
para(doc,
    "W osoczu zaobserwowano istotne statystycznie wzrosty stężeń w przypadku "
    "pięciu aminokwasów. Największa zmiana dotyczyła homoargininy "
    "(\u0394 = +0,048; p = 0,017) oraz argininy (\u0394 = +0,043; p = 0,008), "
    "przy czym obie należą do grup zasadowych lub niestandardowych i wyróżniają się "
    "silnie zaznaczonym szpicem na wykresie pajęczynowym. Równie istotny wzrost "
    "odnotowano dla lizyny (\u0394 = +0,031; p = 0,002 — najniższe p spośród "
    "wszystkich aminokwasów w osoczu), metioniny (\u0394 = +0,026; p = 0,026) "
    "oraz fenyloalaniny (\u0394 = +0,021; p = 0,039). Jedyną istotną zmianę "
    "o kierunku ujemnym w osoczu stanowiła ornityna (\u0394 = \u22120,032; p = 0,044)."
)

para(doc,
    "Na poziomie trendu statystycznego (p < 0,1) w osoczu wzrost zaznaczył się "
    "dla alaniny (\u0394 = +0,028; p = 0,072), treoniny (\u0394 = +0,022; "
    "p = 0,053) i tyrozyny (\u0394 = +0,018; p = 0,091), natomiast seryna "
    "wykazała tendencję do obniżenia stężeń (\u0394 = \u22120,016; p = 0,083)."
)

h2(doc, "Mocz")
para(doc,
    "W moczu istotne zmiany dotyczyły dwóch aminokwasów z grupy niestandardowej. "
    "Tauryna wykazała największą bezwzględną zmianę spośród wszystkich analizowanych "
    "aminokwasów i matryc (\u0394 = +0,128; p = 0,024), a beta-alanina — równie "
    "wyraźny wzrost wydalania (\u0394 = +0,086; p = 0,049). Walina w moczu "
    "znalazła się na granicy istotności (\u0394 = +0,033; p = 0,061). "
    "Pozostałe aminokwasy w moczu nie wykazały istotnych zmian ani wyraźnych "
    "trendów w ciągu 8 tygodni suplementacji."
)

h2(doc, "Podsumowanie (Ryc. 3)")
para(doc,
    "W oparciu o jednowariantowy test Wilcoxona łącznie odnotowano 6 istotnych "
    "zmian w osoczu (5 wzrostów i 1 spadek) oraz 2 istotne wzrosty w moczu. "
    "Profil zmian w osoczu koncentrował się przede wszystkim w grupach aminokwasów "
    "zasadowych (lizyna, arginina, homoarginina) i aromatycznych/siarkowych "
    "(fenyloalanina, metionina), co może sugerować modulację przemian azotowych "
    "i białkowych pod wpływem suplementacji. Zmiany w moczu ograniczyły się do "
    "aminokwasów niestandardowych (tauryna, beta-alanina), co jest spójne z ich "
    "rolą w ekskrecji nerkowej i metabolizmie siarki."
)

# ─────────────────────────────────────────────────────────────────────────────
# SEKCJA 4 — Wyniki per suplement (Supl. Ryc. S1–S17)
# ─────────────────────────────────────────────────────────────────────────────
h1(doc, "Profile aminokwasowe w podziale na suplementy \u2014 materia\u0142 uzupe\u0142niaj\u0105cy")

# Tabela odniesień — plik → numer ryciny
para(doc,
    "Poni\u017csza sekcja odnosi si\u0119 do nast\u0119puj\u0105cych plik\u00f3w graficznych "
    "(katalog figures_supp/, o ile nie zaznaczono inaczej): "
    "S1\u00a0\u2014\u00a0spider_WPC_osocze.png, "
    "S2\u00a0\u2014\u00a0spider_RPI_osocze.png, "
    "S3\u00a0\u2014\u00a0spider_PPI_osocze.png, "
    "S4\u00a0\u2014\u00a0spider_MIX_osocze.png, "
    "S5\u00a0\u2014\u00a0spider_WPC_mocz.png, "
    "S6\u00a0\u2014\u00a0spider_RPI_mocz.png, "
    "S7\u00a0\u2014\u00a0spider_PPI_mocz.png, "
    "S8\u00a0\u2014\u00a0spider_MIX_mocz.png, "
    "S9\u00a0\u2014\u00a0spider_WPC_delta4.png, "
    "S10\u00a0\u2014\u00a0spider_RPI_delta4.png, "
    "S11\u00a0\u2014\u00a0spider_PPI_delta4.png, "
    "S12\u00a0\u2014\u00a0spider_MIX_delta4.png, "
    "S13\u00a0\u2014\u00a0spider_WPC_delta8.png, "
    "S14\u00a0\u2014\u00a0spider_RPI_delta8.png, "
    "S15\u00a0\u2014\u00a0spider_PPI_delta8.png, "
    "S16\u00a0\u2014\u00a0spider_MIX_delta8.png, "
    "S17\u00a0\u2014\u00a0spider_all_mocz_auc_raw.png (katalog figures_supp_auc/)."
)

h2(doc, "Eksploracyjne profile aminokwasowe w osoczu \u2014 poszczeg\u00f3lne suplementy "
        "(S1: spider_WPC_osocze.png, S2: spider_RPI_osocze.png, "
        "S3: spider_PPI_osocze.png, S4: spider_MIX_osocze.png)")
para(doc,
    "Ryciny S1\u2013S4 przedstawiaj\u0105 eksploracyjne wykresy radarowe log\u2081\u2080 st\u0119\u017ce\u0144 "
    "26 aminokwas\u00f3w w osoczu dla ka\u017cdej z czterech badanych grup suplementacyjnych osobno, "
    "z na\u0142o\u017conymi trzema profilami odpowiadaj\u0105cymi punktom czasowym: tydzień 0 (linia niebieska), "
    "tydzień 4 (teal) i tydzień 8 (czerwona). Ryciny maj\u0105 charakter czysto eksploracyjny \u2014 "
    "celem jest pogl\u0105dowa ocena kierunkowo\u015bci i sp\u00f3jno\u015bci zmian w czasie bez formalnego "
    "testowania hipotez."
)
para(doc,
    "We wszystkich grupach profil osocza wykazywa\u0142 wzgl\u0119dnie symetryczny kszta\u0142t zdominowany "
    "przez aminokwasy alifatyczne i zasadowe. Wyra\u017ane poszerzenie profilu w tygodniu 4 "
    "widoczne by\u0142o szczeg\u00f3lnie w grupach RPI (spider_RPI_osocze.png) i PPI (spider_PPI_osocze.png), "
    "co sugeruje szybk\u0105 odpowied\u017a metaboliczn\u0105 na suplementacj\u0119 bia\u0142kiem ro\u015blinnym "
    "w I fazie interwencji. W grupie WPC (spider_WPC_osocze.png) profil tygodnia 4 "
    "i tygodnia 8 by\u0142 bardziej zbli\u017cony do siebie, wskazuj\u0105c na stopniow\u0105 i stabiln\u0105 adaptacj\u0119. "
    "W grupie MIX (spider_MIX_osocze.png) obserwowano nieznaczne obni\u017cenie wybranych frakcji "
    "w tygodniu 4, z cz\u0119\u015bciow\u0105 odbudow\u0105 do tygodnia 8."
)

h2(doc, "Eksploracyjne profile aminokwasowe w moczu \u2014 poszczeg\u00f3lne suplementy "
        "(S5: spider_WPC_mocz.png, S6: spider_RPI_mocz.png, "
        "S7: spider_PPI_mocz.png, S8: spider_MIX_mocz.png)")
para(doc,
    "Ryciny S5\u2013S8 prezentuj\u0105 odpowiednie profile moczu. Profile moczu cechowa\u0142y si\u0119 "
    "wy\u017csz\u0105 zmienno\u015bci\u0105 indywidualn\u0105 ni\u017c osocze i by\u0142y zdominowane przez aminokwasy "
    "niestandardowe (tauryna, beta-alanina, GABA) oraz zasadowe. "
    "Zar\u00f3wno w grupie RPI (spider_RPI_mocz.png), jak i MIX (spider_MIX_mocz.png) "
    "zaznacza\u0142o si\u0119 wyra\u017ane poszerzenie profilu moczu w tygodniu 4, obejmuj\u0105ce aminokwasy "
    "rozga\u0142\u0119zione (walina, leucyna) i zasadowe (lizyna, histydyna, ornityna, cytrulina). "
    "Profile WPC (spider_WPC_mocz.png) i PPI (spider_PPI_mocz.png) by\u0142y wizualnie "
    "stabilniejsze, bez wyra\u017anych przesuniętych mi\u0119dzy punktami czasowymi."
)

h2(doc, "Zmiany \u0394log\u2081\u2080 (tydzień 4 \u2212 tydzień 0) \u2014 poszczeg\u00f3lne suplementy "
        "(S9: spider_WPC_delta4.png, S10: spider_RPI_delta4.png, "
        "S11: spider_PPI_delta4.png, S12: spider_MIX_delta4.png)")
para(doc,
    "Ryciny S9\u2013S12 pokazuj\u0105 zmian\u0119 \u0394log\u2081\u2080 wzgl\u0119dem warto\u015bci wyj\u015bciowej po 4 tygodniach "
    "suplementacji. Linia niebieska odpowiada osoczu, czerwona \u2014 moczowi; znaczniki "
    "istotno\u015bci (jednowariantowy test Wilcoxona vs 0) umieszczone s\u0105 odpowiednio "
    "w pier\u015bcieniu wewn\u0119trznym (osocze) i zewn\u0119trznym (mocz)."
)
para(doc,
    "WPC \u2014 spider_WPC_delta4.png (S9): W tygodniu 4 istotnych zmian st\u0119\u017ce\u0144 aminokwas\u00f3w "
    "w osoczu nie odnotowano (jedynie treonina \u2014 tendencja, p\u00a0=\u00a00,098, \u0394\u00a0=\u00a0+0,023). "
    "W moczu zaznacza\u0142o si\u0119 obni\u017cenie st\u0119\u017cenia alaniny (p\u00a0=\u00a00,020, \u0394\u00a0=\u00a0\u22120,043) "
    "oraz tendencja do spadku glicyny (p\u00a0=\u00a00,055) i asparaginy (p\u00a0=\u00a00,098)."
)
para(doc,
    "RPI \u2014 spider_RPI_delta4.png (S10): Suplementacja RPI wywo\u0142ywa\u0142a po 4 tygodniach "
    "najszerszy zakres istotnych zmian spo\u015br\u00f3d wszystkich grup. W osoczu zidentyfikowano "
    "14 aminokwas\u00f3w ze znamiennym lub granicznym wzrostem st\u0119\u017cenia. Najwy\u017csz\u0105 istotno\u015b\u0107 "
    "statystyczn\u0105 osi\u0105gn\u0119\u0142y: tauryna (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,107), treonina (p\u00a0=\u00a00,008, "
    "\u0394\u00a0=\u00a0+0,073), tyrozyna (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,074) i cytrulina (p\u00a0=\u00a00,008, "
    "\u0394\u00a0=\u00a0+0,055). Wzrost istotny statystycznie stwierdzono r\u00f3wnie\u017c dla leucyny (p\u00a0=\u00a00,016), "
    "metioniny (p\u00a0=\u00a00,039), fenyloalaniny (p\u00a0=\u00a00,039), lizyny (p\u00a0=\u00a00,039), "
    "kwasu asparaginowego (p\u00a0=\u00a00,039) i kwasu glutaminowego (p\u00a0=\u00a00,039). "
    "Tendencje wzrostowe dotyczy\u0142y izoleucyny, waliny, proliny i argininy. "
    "W moczu po 4 tygodniach nie stwierdzono znami\u0105cych zmian."
)
para(doc,
    "PPI \u2014 spider_PPI_delta4.png (S11): W osoczu po 4 tygodniach istotnie wzros\u0142y "
    "st\u0119\u017cenia fenyloalaniny (p\u00a0=\u00a00,005, \u0394\u00a0=\u00a0+0,033), tyrozyny (p\u00a0=\u00a00,024, \u0394\u00a0=\u00a0+0,050) "
    "i alaniny (p\u00a0=\u00a00,042, \u0394\u00a0=\u00a0+0,058), z tendencj\u0105 dla metioniny (p\u00a0=\u00a00,083). "
    "Profil moczu nie wykaza\u0142 istotnych zmian."
)
para(doc,
    "MIX \u2014 spider_MIX_delta4.png (S12): Suplementacja mieszana (MIX) wi\u0105za\u0142a si\u0119 "
    "z przeciwstawnymi kierunkami zmian w osoczu i moczu. W osoczu stwierdzono obni\u017cenie "
    "asparaginy (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0\u22120,040), histydyny (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0\u22120,027) "
    "i kwasu asparaginowego (p\u00a0=\u00a00,027, \u0394\u00a0=\u00a0\u22120,047), przy jednoczesnym wzro\u015bcie "
    "tyrozyny (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,025). W moczu odnotowano wyra\u017any wielokierunkowy "
    "wzrost st\u0119\u017ce\u0144: cytruliny (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,185), ornityny (p\u00a0=\u00a00,008, "
    "\u0394\u00a0=\u00a0+0,100), leucyny (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,094), lizyny (p\u00a0=\u00a00,012, \u0394\u00a0=\u00a0+0,147), "
    "glutaminy (p\u00a0=\u00a00,039, \u0394\u00a0=\u00a0+0,146), waliny (p\u00a0=\u00a00,020, \u0394\u00a0=\u00a0+0,116) "
    "i histydyny (p\u00a0=\u00a00,039, \u0394\u00a0=\u00a0+0,104). Tendencje wzrostowe w moczu dotyczy\u0142y "
    "fenyloalaniny, proliny, homoargininy i kwasu asparaginowego."
)

h2(doc, "Zmiany \u0394log\u2081\u2080 (tydzień 8 \u2212 tydzień 0) \u2014 poszczeg\u00f3lne suplementy "
        "(S13: spider_WPC_delta8.png, S14: spider_RPI_delta8.png, "
        "S15: spider_PPI_delta8.png, S16: spider_MIX_delta8.png)")
para(doc,
    "Ryciny S13\u2013S16 ilustruj\u0105 zmiany \u0394log\u2081\u2080 po pe\u0142nych 8 tygodniach suplementacji."
)
para(doc,
    "WPC \u2014 spider_WPC_delta8.png (S13): Po 8 tygodniach w osoczu stwierdzono istotny "
    "wzrost st\u0119\u017ce\u0144 fenyloalaniny (p\u00a0=\u00a00,010, \u0394\u00a0=\u00a0+0,055) i lizyny (p\u00a0=\u00a00,014, "
    "\u0394\u00a0=\u00a0+0,056) oraz asparaginy (p\u00a0=\u00a00,027, \u0394\u00a0=\u00a0+0,026), treoniny (p\u00a0=\u00a00,049, "
    "\u0394\u00a0=\u00a0+0,046) i cytruliny (p\u00a0=\u00a00,020, \u0394\u00a0=\u00a0+0,023), z tendencj\u0105 wzrostow\u0105 "
    "dla argininy (p\u00a0=\u00a00,064). W moczu po 8 tygodniach nie odnotowano istotnych zmian."
)
para(doc,
    "RPI \u2014 spider_RPI_delta8.png (S14): Po 8 tygodniach profil zmian w osoczu uleg\u0142 "
    "zaw\u0119\u017ceniu w por\u00f3wnaniu z tygodniem 4, jednak utrzymywa\u0142y si\u0119 istotne wzrosty "
    "metioniny (p\u00a0=\u00a00,004, \u0394\u00a0=\u00a0+0,041) i tauryny (p\u00a0=\u00a00,008, \u0394\u00a0=\u00a0+0,079), "
    "a tak\u017ce treoniny (p\u00a0=\u00a00,020, \u0394\u00a0=\u00a0+0,061) i argininy (p\u00a0=\u00a00,039, \u0394\u00a0=\u00a0+0,070). "
    "W moczu po 8 tygodniach jedyna istotna zmiana dotyczy\u0142a treoniny "
    "(p\u00a0=\u00a00,039, \u0394\u00a0=\u00a0+0,070), co sugeruje aktywn\u0105 eliminacj\u0119 nerkow\u0105 tej aminokwasu."
)
para(doc,
    "PPI \u2014 spider_PPI_delta8.png (S15): Profil zmian po 8 tygodniach r\u00f3\u017cni\u0142 si\u0119 "
    "jako\u015bciowo od obserwowanego w tygodniu 4. W osoczu stwierdzono znamienne obni\u017cenie "
    "ornityny (p\u00a0=\u00a00,032, \u0394\u00a0=\u00a0\u22120,076), co przy braku zmian w tygodniu 4 wskazuje "
    "na op\u00f3\u017anion\u0105 odpowied\u017a cyklu mocznikowego. Tendencj\u0119 wzrostow\u0105 wykaza\u0142a homoarginina "
    "(p\u00a0=\u00a00,067, \u0394\u00a0=\u00a0+0,095). W moczu po 8 tygodniach odnotowano wysoce istotny wzrost "
    "tauryny (p\u00a0=\u00a00,005, \u0394\u00a0=\u00a0+0,180) \u2014 najwi\u0119kszy efekt w moczu spo\u015br\u00f3d wszystkich "
    "grup i punkt\u00f3w czasowych w badaniu."
)
para(doc,
    "MIX \u2014 spider_MIX_delta8.png (S16): Po 8 tygodniach efekty suplementacji MIX "
    "by\u0142y wyra\u017anie s\u0142absze ni\u017c w tygodniu 4. W osoczu utrzymywa\u0142o si\u0119 obni\u017cenie "
    "kwasu asparaginowego (p\u00a0=\u00a00,016, \u0394\u00a0=\u00a0\u22120,066) i asparaginy (p\u00a0=\u00a00,047, \u0394\u00a0=\u00a0\u22120,043), "
    "z tendencj\u0105 do obni\u017cenia fenyloalaniny (p\u00a0=\u00a00,078). W moczu stwierdzono jedynie "
    "tendencj\u0119 wzrostow\u0105 waliny (p\u00a0=\u00a00,078), bez innych znami\u0105cych zmian \u2014 w wyra\u017anym "
    "kontra\u015bcie do szerokiego profilu zmian moczowych w tygodniu 4."
)

h2(doc, "Por\u00f3wnanie AUC(0\u20138) st\u0119\u017ce\u0144 aminokwas\u00f3w w moczu mi\u0119dzy grupami suplementacyjnymi "
        "(S17: figures_supp_auc/spider_all_mocz_auc_raw.png)")
para(doc,
    "Rycina S17 \u2014 plik spider_all_mocz_auc_raw.png (katalog figures_supp_auc/) \u2014 "
    "przedstawia por\u00f3wnawczy wykres radarowy pola pod krzyw\u0105 AUC(0\u20138) st\u0119\u017ce\u0144 "
    "aminokwas\u00f3w w moczu dla wszystkich czterech grup suplementacyjnych (WPC, RPI, PPI, MIX). "
    "Test Kruskala\u2013Wallisa bez korekcji na wielokrotne por\u00f3wnania wykaza\u0142 jedn\u0105 istotn\u0105 "
    "r\u00f3\u017cnic\u0119 mi\u0119dzy grupami: tryptofan osi\u0105gn\u0105\u0142 najwy\u017csze warto\u015bci AUC w grupie PPI "
    "(\u0305x\u00a0=\u00a05,67) wobec najni\u017cszych w grupie RPI (4,05), przy H Kruskala\u2013Wallisa "
    "znamiennym statystycznie (p\u00a0=\u00a00,028). Tendencj\u0119 do r\u00f3\u017cnicowania mi\u0119dzy grupami "
    "wykaza\u0142a glutamina (p\u00a0=\u00a00,081; \u0305x: WPC\u00a0=\u00a011,56, RPI\u00a0=\u00a010,88, PPI\u00a0=\u00a011,91, "
    "MIX\u00a0=\u00a011,39). \u017badna z r\u00f3\u017cnic nie prze\u017cy\u0142a korekcji Benjaminiego\u2013Hochberga "
    "(q\u2098\u1d35\u2099\u00a0=\u00a00,74), co wskazuje, \u017ce obserwowane efekty nie osi\u0105gaj\u0105 progu istotno\u015bci "
    "po uwzgl\u0119dnieniu wielokrotnych por\u00f3wna\u0144."
)

# ─────────────────────────────────────────────────────────────────────────────
OUT = '/home/avalon/aminokwasy/results.docx'
doc.save(OUT)
print(f"Saved → {OUT}")
