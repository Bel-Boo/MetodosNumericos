import streamlit as st
import sympy as sp
import math

st.set_page_config(page_title="Desafío Integrador - Cálculo I", page_icon="📐", layout="centered")

st.title("📐 Desafío Integrador — Cálculo I")
st.caption("Error absoluto, error relativo, Series de Taylor y propagación del error")
st.write(
    "Ingresa tus propios datos en cada ejercicio y presiona **Calcular** para ver el "
    "procedimiento paso a paso con tus valores."
)

tab1, tab2, tab3 = st.tabs(
    ["Ejercicio 1 — Placa cuadrada", "Ejercicio 2 — Taylor de eˣ", "Ejercicio 3 — Péndulo"]
)

# =========================================================
# EJERCICIO 1
# =========================================================
with tab1:
    st.header("Ejercicio 1 — Error absoluto, relativo y propagación al área")
    st.markdown(
        "Un ingeniero mide el lado de una placa cuadrada. Se conoce el valor de referencia "
        r"$x_v$ y el valor medido/aproximado $x_a$. El área se calcula como $A = x^2$."
    )

    c1, c2 = st.columns(2)
    with c1:
        xv = st.number_input("Valor verdadero / de referencia  xᵥ (cm)", value=12.5, step=0.1, format="%.4f", key="xv1")
    with c2:
        xa = st.number_input("Valor aproximado / medido  xₐ (cm)", value=12.4, step=0.1, format="%.4f", key="xa1")

    if st.button("Calcular ▶️", key="btn1"):
        Ea = abs(xv - xa)
        Er = Ea / abs(xv) * 100 if xv != 0 else float("nan")

        A = xv ** 2
        dA_dx = 2 * xv          # derivada de A = x^2
        dA = abs(dA_dx) * Ea    # ∆A ≈ |A'(x)| ∆x, con ∆x = Ea, x = xv
        ErA = dA / abs(A) * 100 if A != 0 else float("nan")

        st.subheader("Resultados")

        st.markdown("**a) Error absoluto**")
        st.latex(rf"E_a = |x_v - x_a| = |{xv} - {xa}| = {Ea:.6f}\ \text{{cm}}")

        st.markdown("**b) Error relativo porcentual**")
        st.latex(
            rf"E_r(\%) = \frac{{E_a}}{{|x_v|}}\times 100 = "
            rf"\frac{{{Ea:.6f}}}{{{abs(xv)}}}\times 100 = {Er:.6f}\%"
        )

        st.markdown("**c) Área y propagación del error**")
        st.latex(rf"A = x_v^2 = ({xv})^2 = {A:.6f}\ \text{{cm}}^2")
        st.latex(r"A'(x) = 2x \quad\Rightarrow\quad \Delta A \approx |A'(x_v)|\cdot \Delta x,\ \ \Delta x = E_a")
        st.latex(
            rf"\Delta A \approx |2\cdot {xv}|\cdot {Ea:.6f} = {dA:.6f}\ \text{{cm}}^2"
        )

        st.markdown("**d) Error relativo porcentual propagado al área**")
        st.latex(
            rf"E_r(A)(\%) = \frac{{\Delta A}}{{|A|}}\times 100 = "
            rf"\frac{{{dA:.6f}}}{{{A:.6f}}}\times 100 = {ErA:.6f}\%"
        )

        st.success(
            f"Resumen: Ea = {Ea:.6f} cm | Er = {Er:.4f}% | ΔA = {dA:.6f} cm² | Er(A) = {ErA:.4f}%"
        )

# =========================================================
# EJERCICIO 2
# =========================================================
with tab2:
    st.header("Ejercicio 2 — Taylor, error de aproximación y residuo de Lagrange")
    st.markdown(
        r"Aproximamos $f(x) = e^x$ alrededor de $a$ mediante polinomios de Taylor de "
        r"grado 1 y grado 2, y evaluamos en un punto elegido por el usuario."
    )

    c1, c2 = st.columns(2)
    with c1:
        a2 = st.number_input("Punto de expansión  a", value=0.0, step=0.1, format="%.4f", key="a2")
    with c2:
        x_eval = st.number_input("Punto donde se evalúa  x", value=0.3, step=0.1, format="%.4f", key="xeval2")

    if st.button("Calcular ▶️", key="btn2"):
        x = sp.symbols("x")
        f = sp.exp(x)

        f1 = sp.diff(f, x, 1)
        f2 = sp.diff(f, x, 2)
        f3 = sp.diff(f, x, 3)

        fa = f.subs(x, a2)
        f1a = f1.subs(x, a2)
        f2a = f2.subs(x, a2)

        # Polinomios de Taylor
        P1 = fa + f1a * (x - a2)
        P2 = P1 + (f2a / 2) * (x - a2) ** 2

        P1_val = float(P1.subs(x, x_eval))
        P2_val = float(P2.subs(x, x_eval))
        real_val = math.exp(x_eval)

        Ea1 = abs(real_val - P1_val)
        Er1 = Ea1 / abs(real_val) * 100 if real_val != 0 else float("nan")

        Ea2 = abs(real_val - P2_val)
        Er2 = Ea2 / abs(real_val) * 100 if real_val != 0 else float("nan")

        # Cota del residuo de Lagrange para P2: R2 = f'''(xi)/3! * (x-a)^3, xi entre a y x
        # Acotamos e^xi por e^max(a, x_eval) (el mayor de los dos extremos, como en el ejemplo)
        cota_exp = math.exp(max(a2, x_eval))
        h = x_eval - a2
        R2_cota = abs(cota_exp / 6 * h ** 3)

        st.subheader("Resultados")

        st.markdown("**a) Polinomios de Taylor alrededor de a**")
        st.latex(rf"f(x) = e^x,\quad f'(x)=e^x,\quad f''(x)=e^x,\quad f'''(x)=e^x")
        st.latex(
            rf"P_1(x) = f(a) + f'(a)(x-a) = {float(fa):.6f} + {float(f1a):.6f}(x - {a2})"
        )
        st.latex(
            rf"P_2(x) = P_1(x) + \frac{{f''(a)}}{{2!}}(x-a)^2 = "
            rf"{float(fa):.6f} + {float(f1a):.6f}(x-{a2}) + {float(f2a)/2:.6f}(x-{a2})^2"
        )

        st.markdown(f"**b) Evaluación en x = {x_eval}**")
        st.latex(rf"P_1({x_eval}) = {P1_val:.6f}")
        st.latex(rf"P_2({x_eval}) = {P2_val:.6f}")
        st.latex(rf"e^{{{x_eval}}} = {real_val:.6f}\ \text{{(valor real)}}")

        st.markdown("**c) Error absoluto y relativo porcentual de cada aproximación**")
        col1, col2 = st.columns(2)
        with col1:
            st.write("Con P₁ (grado 1):")
            st.latex(rf"E_a = |{real_val:.6f} - {P1_val:.6f}| = {Ea1:.6f}")
            st.latex(rf"E_r(\%) = {Er1:.6f}\%")
        with col2:
            st.write("Con P₂ (grado 2):")
            st.latex(rf"E_a = |{real_val:.6f} - {P2_val:.6f}| = {Ea2:.6f}")
            st.latex(rf"E_r(\%) = {Er2:.6f}\%")

        st.markdown("**d) Cota del residuo de Lagrange (para P₂)**")
        st.latex(
            r"R_2(x) = \frac{f'''(\xi)}{3!}(x-a)^3,\quad \xi \in (a,x),\quad "
            r"\text{acotando } e^{\xi} \le e^{\max(a,x)}"
        )
        st.latex(
            rf"R_2 \le \frac{{e^{{{max(a2, x_eval)}}}}}{{6}}\cdot ({x_eval}-{a2})^3 = {R2_cota:.6f}"
        )
        st.info(
            f"Comparación: el error absoluto real de P₂ fue {Ea2:.6f}, "
            f"y la cota teórica del residuo es {R2_cota:.6f}. "
            f"{'✅ La cota es mayor o igual al error real, como se espera.' if R2_cota >= Ea2 else '⚠️ Revisa los datos: la cota debería ser ≥ al error real.'}"
        )

# =========================================================
# EJERCICIO 3
# =========================================================
with tab3:
    st.header("Ejercicio 3 — Síntesis integradora: péndulo simple")
    st.markdown(
        r"Estimación de $g$ mediante un péndulo simple: $g = \dfrac{4\pi^2 L}{T^2}$"
    )

    c1, c2 = st.columns(2)
    with c1:
        L = st.number_input("Longitud  L (m)", value=1.000, step=0.001, format="%.4f", key="L3")
        dL = st.number_input("Incertidumbre  ΔL (m)", value=0.002, step=0.001, format="%.4f", key="dL3")
    with c2:
        T = st.number_input("Período  T (s)", value=2.006, step=0.001, format="%.4f", key="T3")
        dT = st.number_input("Incertidumbre  ΔT (s)", value=0.004, step=0.001, format="%.4f", key="dT3")

    g_real = st.number_input("Valor real de g (m/s²)", value=9.8, step=0.01, format="%.4f", key="greal3")

    if st.button("Calcular ▶️", key="btn3"):
        Lc, Tc = sp.symbols("L T", positive=True)
        g_expr = 4 * sp.pi ** 2 * Lc / Tc ** 2

        dg_dL = sp.diff(g_expr, Lc)
        dg_dT = sp.diff(g_expr, Tc)

        g_val = float(g_expr.subs({Lc: L, Tc: T}))
        dg_dL_val = float(dg_dL.subs({Lc: L, Tc: T}))
        dg_dT_val = float(dg_dT.subs({Lc: L, Tc: T}))

        Ea = abs(g_real - g_val)
        Er = Ea / abs(g_real) * 100 if g_real != 0 else float("nan")

        dg_prop = abs(dg_dL_val) * dL + abs(dg_dT_val) * dT

        st.subheader("Resultados")

        st.markdown("**a) Valor experimental de g y comparación con el valor real**")
        st.latex(rf"g = \frac{{4\pi^2 L}}{{T^2}} = \frac{{4\pi^2 ({L})}}{{({T})^2}} = {g_val:.6f}\ \text{{m/s}}^2")
        st.latex(rf"E_a = |g_{{real}} - g| = |{g_real} - {g_val:.6f}| = {Ea:.6f}\ \text{{m/s}}^2")
        st.latex(rf"E_r(\%) = \frac{{E_a}}{{|g_{{real}}|}}\times 100 = {Er:.6f}\%")

        st.markdown("**b) Derivadas parciales**")
        st.latex(rf"\frac{{\partial g}}{{\partial L}} = \frac{{4\pi^2}}{{T^2}} = {dg_dL_val:.6f}")
        st.latex(rf"\frac{{\partial g}}{{\partial T}} = -\frac{{8\pi^2 L}}{{T^3}} = {dg_dT_val:.6f}")

        st.markdown("**c) Propagación del error**")
        st.latex(
            r"\Delta g \approx \left|\frac{\partial g}{\partial L}\right|\Delta L + "
            r"\left|\frac{\partial g}{\partial T}\right|\Delta T"
        )
        st.latex(
            rf"\Delta g \approx |{dg_dL_val:.6f}|({dL}) + |{dg_dT_val:.6f}|({dT}) = {dg_prop:.6f}\ \text{{m/s}}^2"
        )
        if dg_prop >= Ea:
            st.info(
                f"✅ Coherente: la incertidumbre propagada (Δg = {dg_prop:.6f}) es mayor o igual "
                f"a la discrepancia observada (Ea = {Ea:.6f}), por lo que el error experimental "
                f"explica razonablemente la diferencia con el valor real."
            )
        else:
            st.warning(
                f"⚠️ La incertidumbre propagada (Δg = {dg_prop:.6f}) es menor a la discrepancia "
                f"observada (Ea = {Ea:.6f}). Esto sugiere que hay otras fuentes de error además "
                f"de las incertidumbres de medición de L y T."
            )

        st.markdown("**d) Taylor de g(T) alrededor de T = 2 (con L fijo)**")
        Tsym = sp.symbols("T", positive=True)
        gT = 4 * sp.pi ** 2 * L / Tsym ** 2
        gT_prime = sp.diff(gT, Tsym)

        a_T = 2.0
        gT_a = float(gT.subs(Tsym, a_T))
        gT_prime_a = float(gT_prime.subs(Tsym, a_T))

        P1_T = gT_a + gT_prime_a * (T - a_T)

        st.latex(rf"g(T) = \frac{{4\pi^2 ({L})}}{{T^2}},\qquad g'(T) = -\frac{{8\pi^2 ({L})}}{{T^3}}")
        st.latex(rf"g(2) = {gT_a:.6f}, \quad g'(2) = {gT_prime_a:.6f}")
        st.latex(
            rf"P_1(T) = g(2) + g'(2)(T-2) \;\Rightarrow\; P_1({T}) = "
            rf"{gT_a:.6f} + ({gT_prime_a:.6f})({T}-2) = {P1_T:.6f}\ \text{{m/s}}^2"
        )
        st.latex(rf"\text{{Cálculo directo (inciso a): }} g({T}) = {g_val:.6f}\ \text{{m/s}}^2")

        diff_taylor = abs(g_val - P1_T)
        st.info(
            f"La diferencia entre la aproximación lineal de Taylor y el cálculo directo es "
            f"{diff_taylor:.6f} m/s², muy cercana a Δg = {dg_prop:.6f} (parte debida a ΔT). "
            f"Esto ilustra que la propagación del error de primer orden **es**, en esencia, "
            f"una aplicación del polinomio de Taylor de grado 1."
        )

st.divider()
st.caption(
    "App creada con Streamlit para el Desafío Integrador de Cálculo I "
    "(Error absoluto, relativo, Series de Taylor y propagación del error)."
)
