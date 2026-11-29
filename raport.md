## 4. Podsumowanie wyników estymacji w kontekście braków danych

W analizowanym zbiorze (`n = 805`) odsetek braków pomiaru końcowego `y_t2` wynosi **28,2%** (`227` obserwacji), przy czym braki występują częściej w grupie kontrolnej `trt = 2` (**33,4%**) niż w grupie badanej `trt = 1` (**22,4%**). Dodatkowo na starcie badania zaobserwowano wyraźną nierównowagę cech towarzyszących `x1` i `x2` między grupami oraz istotnie większą wariancję zmian `chg` w grupie kontrolnej (`SD = 2,80` wobec `SD = 1,88` w grupie badanej; test Levene’a `p < 0,0001`).

W celu oceny wrażliwości wniosków na przyjęte założenia o mechanizmie braków danych zestawiono wyniki modelu ANCOVA (`chg = β₀ + β₁·trt + β₂·y_t1`) uzyskane czterema podejściami:
1. **CC (Complete Case)** – estymacja na pełnych obserwacjach (`n = 578`), poprawna przy założeniu MCAR lub gdy braki zależą wyłącznie od zmiennych objaśniających modelu analizy.
2. **MI (MAR – model wspólny)** – wielokrotna imputacja (`m = 500`) ze wspólną wariancją reszt dla obu grup.
3. **MI (MAR – model osobny `by="trt"`)** – wariant uwzględniający heterogeniczność wariancji między grupami poprzez dopasowanie osobnych modeli imputacyjnych w `trt = 1` i `trt = 2`.
4. **MNAR (tipping-point)** – analiza wrażliwości z przesunięciem δ wartości imputowanych w grupie `trt = 1`.

**Tabela 4.1.** Zestawienie oszacowań modelu ANCOVA dla różnych mechanizmów braków danych

| Podejście / Scenariusz | LS-mean `trt=1` | LS-mean `trt=2` | Efekt `β₁` (`trt=1 − trt=2`) | SE (`β₁`) | 95% CI dla `β₁` | p-value | Decyzja (α = 0,05) |
|---|---:|---:|---:|---:|---|---:|---|
| **CC (MCAR)** | 0,6013 | 0,0536 | 0,5477 | 0,1968 | (0,161; 0,934) | 0,0056 | Istotny wpływ `trt` |
| **MI MAR (model wspólny)** | 0,5838 | 0,0454 | 0,5384 | 0,1973 | (0,151; 0,926) | 0,0066 | Istotny wpływ `trt` |
| **MI MAR (osobny `by="trt"`)** | 0,5935 | 0,0370 | 0,5565 | 0,2021 | (0,160; 0,954) | 0,0061 | Istotny wpływ `trt` |
| **MNAR (punkt krytyczny δ\*)** | *[od osoby 4]* | *[od osoby 4]* | *[od osoby 4]* | *[od osoby 4]* | *[od osoby 4]* | ~0,0500 | Granica istotności |

**Wnioski końcowe:**
- **Wpływ czynnika `trt`:** Przy założeniach MCAR oraz MAR czynnik `trt` powoduje statystycznie istotny wzrost badanej cechy o **0,54–0,56 jednostki** względem grupy kontrolnej (`p < 0,01`). W grupie `trt = 1` obserwuje się istotną poprawę względem stanu wyjściowego (średnia skorygowana zmiana wynosi `+0,58` do `+0,60`, `p < 0,0001`), podczas gdy w grupie kontrolnej `trt = 2` zmiana jest nieistotna i bliska zeru (`+0,04` do `+0,05`, `p > 0,70`).
- **Wpływ korekty MAR oraz heteroskedastyczności:** Przejście z analizy pełnych przypadków (CC) do imputacji wielokrotnej (MAR) zmienia ocenę efektu `β₁` o niespełna `0,01` jednostki. Wynika to z faktu, że zmienne najsilniej wyjaśniające braki (`trt` i `y_t1`) są już obecne jako kowarianty w modelu ANCOVA. Zastosowanie osobnych modeli imputacyjnych w grupach (`by="trt"`) nieco dokładniej różnicuje precyzję oszacowań w grupach (niższy `SE` w `trt = 1`: `0,1341` vs `0,1381`, wyższy w `trt = 2`: `0,1518` vs `0,1421`), nie zmieniając jednak konkluzji merytorycznej (`β₁ = 0,5565`, `p = 0,0061`).
- **Odporność na odstępstwa MNAR:** *(uzupełnić jednym zdaniem po otrzymaniu wartości δ\* od osoby 4, odnosząc δ\* do odchylenia standardowego `chg` w grupie `trt = 1`, które wynosi `1,88`)*.

---

## 5. Diagnostyka imputacji i propozycja miary oceny jakości imputacji

### 5.1. Zaproponowana miara diagnostyczna: Frakcja brakującej informacji λ (FMI) w połączeniu z testem zgodności rozkładów (KS / iloraz odchyleń standardowych)

Do oceny jakości imputacji w kontekście modelu ANCOVA proponujemy dwuczłonową miarę diagnostyczną:
1. **Parametryczną miarę utraty informacji dla konkretnego estymatora modelu – frakcję brakującej informacji $\lambda$ (Fraction of Missing Information, FMI)** z reguł Rubina:
   $$\lambda = \frac{r + \frac{2}{\nu + 3}}{r + 1}, \qquad \text{gdzie } r = \frac{\left(1 + \frac{1}{m}\right) B}{W}$$
   wraz z **efektywnością względną** $(1 + \lambda/m)^{-1}$ oraz **błędem Monte Carlo oszacowania** $MCSE(\bar{\theta}) = \sqrt{B / m}$.
2. **Dystrybucyjną miarę zgodności rozkładów wartości imputowanych i obserwowanych** w podgrupach: statystykę testu Kołmogorowa–Smirnowa ($D_{KS}$) oraz iloraz odchyleń standardowych ($SD_{imp} / SD_{obs}$).

**Tabela 5.1.** Miary diagnostyczne imputacji (reguły Rubina oraz zgodność rozkładów `chg`)

| Wariant modelu imputacyjnego | Parametr / Grupa | $W$ (wewn.) | $B$ (między) | $T$ (całk.) | $r$ | $\gamma$ | $\lambda$ (FMI) | Efektywność ($m=500$) | $SD_{obs}$ vs $SD_{imp}$ | Test KS ($D_{KS}$, $p$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| **MAR (wspólny)** | Efekt `β₁` (`trt=1−2`) | 0,0279 | 0,0110 | 0,0389 | 0,3934 | 0,2824 | **0,2851** | 0,9994 | — | — |
| **MAR (wspólny)** | Grupa `trt = 1` | 0,0147 | 0,0043 | 0,0191 | 0,2933 | 0,2268 | **0,2294** | 0,9995 | 1,88 vs **2,41** | 0,0808 (`p = 0,041`) |
| **MAR (wspólny)** | Grupa `trt = 2` | 0,0132 | 0,0070 | 0,0202 | 0,5332 | 0,3478 | **0,3506** | 0,9993 | 2,80 vs **2,40** | 0,0813 (`p = 0,045`) |
| **MAR (osobny `by="trt"`)** | Efekt `β₁` (`trt=1−2`) | 0,0289 | 0,0119 | 0,0408 | 0,4144 | 0,2930 | **0,2957** | 0,9994 | — | — |
| **MAR (osobny `by="trt"`)** | Grupa `trt = 1` | 0,0152 | 0,0027 | 0,0180 | 0,1801 | 0,1526 | **0,1552** | 0,9997 | 1,88 vs **1,91** | 0,0302 (`p = 0,945`) |
| **MAR (osobny `by="trt"`)** | Grupa `trt = 2` | 0,0136 | 0,0094 | 0,0230 | 0,6921 | 0,4090 | **0,4119** | 0,9992 | 2,80 vs **2,85** | 0,0500 (`p = 0,467`) |

### 5.2. Uzasadnienie wyboru miar

- **Przewaga $\lambda$ nad surowym odsetkiem braków (28,2%):** Prosty odsetek brakujących obserwacji traktuje każdy brak jednakowo i nie uwzględnia tego, ile informacji o zmiennej wynikowej `y_t2` można odtworzyć na podstawie silnie skorelowanego pomiaru wyjściowego `y_t1` (`t = 7,50` w modelu imputacyjnym). Miara $\lambda$ kwantyfikuje rzeczywistą utratę precyzji dla konkretnego estymatora modelu analizy. W wariancie z osobnymi modelami (`by="trt"`) dla grupy `trt = 1` (gdzie braków jest mniej i wariancja jest mniejsza) frakcja brakującej informacji wynosi zaledwie **$\lambda = 0,155$**, podczas gdy dla grupy kontrolnej `trt = 2` (33,4% braków oraz duży rozrzut wyników) sięga **$\lambda = 0,412$**.
- **Kontrola stabilności symulacji (dobór liczby imputacji $m$):** Na podstawie $\lambda$ obliczamy efektywność względną $(1 + \lambda/m)^{-1}$. Dla `m = 500` wynosi ona **0,9992–0,9997**, a błąd Monte Carlo oceny `β₁` to zaledwie $\sqrt{0,0119 / 500} \approx 0,0049$. Wykres stabilności względem liczby imputacji (Rys. 5.1) potwierdza, że powyżej `m = 200` zarówno ocena punktowa `β₁`, jak i jej błąd standardowy `SE(β₁)` pozostają praktycznie stałe.
- **Wykrywanie błędnej specyfikacji rozrzutu (model wspólny vs osobny `by="trt"`):** Sama analiza średnich nie wykrywa problemu uśredniania wariancji reszt. W klasycznym modelu wspólnym odchylenie standardowe wartości imputowanych wynosi `2,41` w `trt = 1` oraz `2,40` w `trt = 2`, co prowadzi do odrzucenia zgodności rozkładów z danymi obserwowanymi w teście Kołmogorowa–Smirnowa (`p = 0,041` oraz `p = 0,045`). Dopiero dopuszczenie osobnych modeli w grupach (`by="trt"`) wiernie odtwarza rozrzut w obu ramionach badania (`SD = 1,91` wobec `1,88` w `trt = 1`, `p_KS = 0,945`; `SD = 2,85` wobec `2,80` w `trt = 2`, `p_KS = 0,467`; Rys. 5.2).

![Stabilność oceny efektu leczenia względem liczby imputacji](wyniki_5/diag_stabilnosc_m.png)

![Porównanie rozkładów wartości obserwowanych i imputowanych](wyniki_5/diag_rozklady_obs_vs_imp.png)