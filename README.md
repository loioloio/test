# Problemas de escalado en física teórica y matemática: gravedad cuántica y regularidad de Navier-Stokes en tres dimensiones

*Notas de trabajo sobre dos obstrucciones abiertas vinculadas a la pérdida de control en escalas pequeñas.*

## 1. Introducción

En apariencia, la cuantización del campo gravitatorio y la existencia global de soluciones suaves para las ecuaciones de Navier-Stokes pertenecen a mundos distintos: el primero pertenece a la física teórica de altas energías y a la geometría lorentziana; el segundo, al análisis clásico de ecuaciones en derivadas parciales. Sin embargo, cuando se examinan las razones técnicas por las que ambos problemas resisten desde hace décadas, aparece un mismo obstáculo estructural bajo dos formas distintas: el comportamiento bajo reescalado hace que los mecanismos de control conocidos pierdan eficacia precisamente en el límite de distancias cortas.

En la gravedad perturbativa, ese fenómeno se manifiesta como no renormalizabilidad por conteo de potencias; en la hidrodinámica viscosa tridimensional, como supercriticidad de la energía cinética. En las secciones siguientes se recogen los argumentos principales que sitúan ambos bloqueos y se desarrolla con mayor detalle la estructura analítica del caso de Navier-Stokes en $\mathbb{R}^3$.

## 2. La obstrucción ultravioleta en la gravedad cuántica

Si se intenta aplicar el formalismo estándar de teoría cuántica de campos a la relatividad general, el problema surge ya al inspeccionar las dimensiones de la acción de Einstein-Hilbert. Trabajando en unidades naturales ($\hbar = c = 1$), la acción es adimensional y toma la forma

$$S_{\mathrm{EH}} = \frac{1}{16\pi G} \int d^4 x \sqrt{-g}\, R.$$

Como el elemento de volumen tiene dimensión $[d^4 x] = M^{-4}$, la métrica $g_{\mu\nu}$ es adimensional y el escalar de Ricci $R$ contiene dos derivadas de la métrica (de modo que $[R] = M^2$), la constante de Newton debe satisfacer necesariamente

$$[G] = M^{-2}.$$

El signo negativo en el exponente de masa condiciona todo el programa perturbativo. Al expandir la métrica en torno al espacio-tiempo plano de Minkowski mediante $g_{\mu\nu} = \eta_{\mu\nu} + \kappa h_{\mu\nu}$, con $\kappa = \sqrt{32\pi G}$ para normalizar canónicamente el término cinético del gravitón $h_{\mu\nu}$, el desarrollo de $\sqrt{-g}\, R$ produce una serie infinita de vértices de interacción proporcionales a $\kappa^n h^n (\partial h)^2$, gobernados por una constante de acoplamiento con dimensión $[\kappa] = M^{-1}$.

En cualquier teoría cuántica de campos con acoplamiento de dimensión de masa negativa, el grado superficial de divergencia de los diagramas de Feynman aumenta con el número de lazos. Aunque en gravedad pura en cuatro dimensiones las divergencias a un lazo se cancelan sobre las ecuaciones de movimiento por identidades topológicas y redefiniciones de campo ('t Hooft y Veltman, 1974), a dos lazos aparece un contratérmino cúbico en el tensor de Riemann que no se anula (Goroff y Sagnotti, 1986), y en presencia de materia la no renormalizabilidad surge ya a un lazo. Cada orden sucesivo exige fijar nuevos parámetros libres de orden superior en curvatura. Como teoría efectiva válida a energías muy inferiores a la masa de Planck, el formalismo funciona perfectamente; como teoría fundamental completa en el ultravioleta, pierde capacidad predictiva.

Al obstáculo técnico de la renormalización se suma una incompatibilidad conceptual más honda. La mecánica cuántica y la teoría cuántica de campos requieren una estructura causal fija y un parámetro temporal externo respecto al cual formular relaciones de conmutación a tiempos iguales y evolución unitaria. En relatividad general no existe tal escenario rígido: la propia métrica $g_{\mu\nu}$ es el campo dinámico que determina los conos de luz y, por tanto, qué sucesos están causalmente conectados o separados espacialmente. Si la métrica entra en superposición cuántica, la estructura causal deja de estar bien definida de manera clásica y desaparece el marco sobre el que habitualmente se construye la cuantización.

A este cuadro se añade la anomalía de la energía del vacío, conocida como el problema de la constante cosmológica. Si se estima la densidad de energía del punto cero de los campos cuánticos imponiendo un corte ultravioleta en la escala de Planck ($M_{\mathrm{Pl}} \sim 10^{19}\ \mathrm{GeV}$), se obtiene $\rho_{\mathrm{vac}} \sim M_{\mathrm{Pl}}^4 \sim 10^{76}\ \mathrm{GeV}^4$, frente a la densidad efectiva inferida de la expansión acelerada del universo, $\rho_\Lambda \sim 10^{-47}\ \mathrm{GeV}^4$. La discrepancia ronda los 120 órdenes de magnitud. Incluso abandonando el corte ingenuo en favor de regularización dimensional, las contribuciones asociadas a masas ya conocidas en la escala electrodébil siguen exigiendo una cancelación fina de decenas de órdenes de magnitud con el término desnudo de la acción, sin ninguna simetría verificada que proteja ese ajuste.

Lo que vuelve especialmente difícil avanzar no es solo la ausencia de un formalismo cerrado, sino la distancia experimental. La energía característica a la que los efectos gravitatorios cuánticos dejan de ser perturbativos, $M_{\mathrm{Pl}} \sim 10^{19}\ \mathrm{GeV}$, se sitúa unos quince órdenes de magnitud por encima de los colisionadores actuales. Las principales propuestas en liza (teoría de cuerdas, gravedad cuántica de lazos o seguridad asintótica) se desarrollan así casi sin la disciplina directa de datos en su régimen natural.

## 3. Supercriticidad y geometría en las ecuaciones de Navier-Stokes en $\mathbb{R}^3$

Un fenómeno análogo de pérdida de control en escalas pequeñas, pero formulado en términos completamente rigurosos y con ecuaciones conocidas desde el siglo XIX, aparece en el problema de regularidad global para un fluido incompresible y viscoso en todo el espacio tridimensional.

### 3.1. Formulación, energía y simetría de escala

Consideremos las ecuaciones de Navier-Stokes en $\mathbb{R}^d$ con viscosidad cinemática $\nu > 0$ y densidad unidad:

$$\partial_t u + (u \cdot \nabla) u = -\nabla p + \nu \Delta u, \qquad \nabla \cdot u = 0,$$

sujetas a un dato inicial $u(x,0) = u_0(x)$ suave, de divergencia nula y con decaimiento suficiente en el infinito. La cuestión abierta en $d = 3$ consiste en decidir si la solución permanece suave para todo $t > 0$ o si existen datos iniciales suaves para los que se produce una pérdida de regularidad en tiempo finito.

Multiplicando la ecuación escalarmente por $u$, integrando sobre $\mathbb{R}^d$ y utilizando $\nabla \cdot u = 0$ junto con integración por partes, tanto el gradiente de presión como el término convectivo se anulan exactamente, puesto que $\int_{\mathbb{R}^d} (u \cdot \nabla) u \cdot u\, dx = \frac{1}{2}\int_{\mathbb{R}^d} u \cdot \nabla(|u|^2)\, dx = 0$. Queda así la identidad de energía, única cota global a priori disponible sin hipótesis adicionales sobre el tamaño del dato inicial:

$$E(t) + \nu \int_0^t \|\nabla u(s)\|_{L^2}^2\, ds = E_0, \qquad E(t) = \frac{1}{2}\|u(t)\|_{L^2}^2.$$

El punto decisivo aparece al confrontar esta identidad con la invariancia exacta de escala del sistema. Si $(u, p)$ resuelve las ecuaciones de Navier-Stokes, entonces, para cualquier $\lambda > 0$, la familia reescalada

$$u_\lambda(x, t) = \lambda u(\lambda x, \lambda^2 t), \qquad p_\lambda(x, t) = \lambda^2 p(\lambda x, \lambda^2 t)$$

también es solución. Concentrar una estructura del fluido en una escala espacial pequeña $L = \lambda^{-1} \to 0$ equivale a hacer crecer $\lambda \to \infty$. Mediante el cambio de variables $y = \lambda x$ ($dx = \lambda^{-d} dy$), la energía cinética transforma como

$$E(u_\lambda)(t) = \frac{1}{2}\int_{\mathbb{R}^d} \lambda^2 |u(\lambda x, \lambda^2 t)|^2\, dx = \lambda^{2 - d} E(u)(\lambda^2 t).$$

La integral espacio-temporal de disipación presenta exactamente el mismo exponente: al cambiar también $s = \lambda^2 t$ ($dt = \lambda^{-2} ds$), se obtiene

$$\int_0^T \int_{\mathbb{R}^d} |\nabla_x u_\lambda(x, t)|^2\, dx\, dt = \lambda^{4 - d - 2} \int_0^{\lambda^2 T} \int_{\mathbb{R}^d} |\nabla_y u(y, s)|^2\, dy\, ds = \lambda^{2 - d} \int_0^{\lambda^2 T} \|\nabla u(s)\|_{L^2}^2\, ds.$$

El contraste entre dos y tres dimensiones es inmediato. En $d = 2$, el exponente es $2 - d = 0$: tanto la energía como la disipación son cantidades críticas (invariantes de escala), y la regularidad global se sigue sin dificultad una vez que además se incorpora la conservación de enstrofía. En $d = 3$, en cambio, el exponente es $-1$, lo que convierte a la energía en una cantidad supercrítica. Al reducir la escala espacial $L = \lambda^{-1} \to 0$, la energía necesaria para sostener un colapso autosimilar decrece linealmente con $L$. Dicho de manera física, conservar la energía dentro de una región de diámetro $L$ ($U^2 L^3 \lesssim E_0$) solo restringe la velocidad característica a $U \lesssim E_0^{1/2} L^{-3/2}$. Al sustituir esa cota en el cociente entre el término inercial y el término viscoso, el número de Reynolds local diverge al estrecharse la escala:

$$\mathrm{Re}_L = \frac{U L}{\nu} \lesssim \frac{E_0^{1/2}}{\nu}\, L^{-1/2} \xrightarrow[L \to 0]{} +\infty.$$

Desde el punto de vista de la energía, la viscosidad no logra dominar a la no linealidad en las escalas pequeñas.

### 3.2. La brecha en las normas espacio-temporales y en el balance de enstrofía

El mismo desfase puede cuantificarse con precisión en espacios de Lebesgue mixtos $L^q_t L^p_x$ en tres dimensiones. Bajo el reescalado de Navier-Stokes,

$$\|u_\lambda\|_{L^q_t L^p_x} = \lambda^{1 - \frac{2}{q} - \frac{3}{p}} \|u\|_{L^q_t L^p_x}.$$

Los espacios invariantes de escala, o espacios críticos, vienen dados por la relación de Ladyzhenskaya-Prodi-Serrin:

$$\frac{2}{q} + \frac{3}{p} = 1, \qquad 3 \le p \le \infty, \quad 2 \le q \le \infty.$$

Se sabe que el control de la solución en cualquiera de estos espacios excluye la aparición de singularidades, incluido el delicado caso extremo $L^\infty_t L^3_x$, resuelto por Escauriaza, Seregin y Šverák (2003). Sin embargo, la identidad de energía solo coloca a la solución en $L^\infty_t L^2_x \cap L^2_t \dot{H}^1_x$. Utilizando la inmersión de Sobolev $\dot{H}^1(\mathbb{R}^3) \hookrightarrow L^6(\mathbb{R}^3)$ e interpolando entre $L^\infty_t L^2_x$ y $L^2_t L^6_x$, los espacios a priori accesibles satisfacen todos ellos

$$\frac{2}{q} + \frac{3}{p} = \frac{3}{2}.$$

Entre el $3/2$ que concede la física elemental de la energía y el $1$ que exige el cierre analítico media una brecha exacta de $1/2$.

Conviene ver cómo se traduce exactamente esa brecha en la evolución de la vorticidad $\omega = \nabla \times u$. Tomando el rotacional de la ecuación del momento se elimina la presión y se obtiene

$$\partial_t \omega + (u \cdot \nabla) \omega = (\omega \cdot \nabla) u + \nu \Delta \omega.$$

En dos dimensiones, $\omega$ es perpendicular al plano del flujo y el término de estiramiento $(\omega \cdot \nabla) u$ se anula idénticamente. En tres dimensiones, en cambio, ese término gobierna la amplificación de gradientes. Si descomponemos el gradiente de velocidad en su parte simétrica (tensor de deformación $S = \frac{1}{2}(\nabla u + (\nabla u)^T)$) y su parte antisimétrica $\Omega$, se tiene $\omega^T \Omega \omega = 0$. Por otro lado, para campos de divergencia nula en $\mathbb{R}^3$, el teorema de Plancherel garantiza que $\|\omega\|_{L^2}^2 = \|\nabla u\|_{L^2}^2$, pues en espacio de Fourier $|k \times \hat{u}|^2 = |k|^2|\hat{u}|^2 - |k \cdot \hat{u}|^2 = |k|^2|\hat{u}|^2$. Definiendo la enstrofía $y(t) = \|\omega(t)\|_{L^2}^2$, la proyección de la ecuación de vorticidad sobre $\omega$ da

$$\frac{1}{2}\dot{y} + \nu \|\nabla \omega\|_{L^2}^2 = \int_{\mathbb{R}^3} \omega^T S \omega\, dx.$$

A partir de aquí, si acotamos el segundo miembro prescindiendo de la geometría fina del alineamiento entre $\omega$ y $S$, el cálculo es directo. Por la desigualdad de Hölder,

$$\left|\int_{\mathbb{R}^3} \omega^T S \omega\, dx\right| \le \|S\|_{L^3} \|\omega\|_{L^3}^2.$$

Como $\nabla u$ (y por tanto $S$) se recupera a partir de $\omega$ mediante un operador integral singular de tipo Calderón-Zygmund derivado de la ley de Biot-Savart, acotado en $L^p(\mathbb{R}^3)$ para todo $1 < p < \infty$, existe una constante absoluta $C_0$ tal que $\|S\|_{L^3} \le C_0 \|\omega\|_{L^3}$. Combinando luego la interpolación entre $L^2$ y $L^6$ ($\|\omega\|_{L^3} \le \|\omega\|_{L^2}^{1/2} \|\omega\|_{L^6}^{1/2}$) con la desigualdad de Sobolev $\|\omega\|_{L^6} \le C_S \|\nabla \omega\|_{L^2}$, llegamos a

$$\left|\int_{\mathbb{R}^3} \omega^T S \omega\, dx\right| \le C_0 C_S^{3/2} \|\omega\|_{L^2}^{3/2} \|\nabla \omega\|_{L^2}^{3/2}.$$

Aplicando la desigualdad de Young con exponentes conjugados $(4/3, 4)$ para absorber el término en $\|\nabla \omega\|_{L^2}^2$ dentro de la disipación viscosa, resulta

$$C_0 C_S^{3/2} \|\omega\|_{L^2}^{3/2} \|\nabla \omega\|_{L^2}^{3/2} \le \frac{\nu}{2}\|\nabla \omega\|_{L^2}^2 + \frac{C'}{\nu^3} \|\omega\|_{L^2}^6.$$

Sustituyendo esta estimación en el balance de enstrofía y recordando que la integral temporal de $y(t) = \|\nabla u(t)\|_{L^2}^2$ está controlada por la energía inicial, el problema se condensa en el par de desigualdades

$$\dot{y} \le \frac{C}{\nu^3}\, y^3, \qquad \int_0^\infty y(t)\, dt \le \frac{E_0}{\nu}.$$

Es instructivo detenerse en lo cerca que queda esto de cerrar el teorema. Si el exponente en la primera desigualdad hubiese sido $y^2$ en lugar de $y^3$, dividir por $y$ e integrar daría de inmediato $\ln(y(t)/y(0)) \le \tilde{C}\int_0^t y(s)\, ds \le \tilde{C} E_0/\nu$, acotando globalmente la enstrofía para cualquier dato inicial. Con $y^3$, lo más que podemos hacer es dividir por $y^2$, lo que equivale a escribir $-\frac{d}{dt}(y^{-1}) \le \frac{C}{\nu^3} y$. Integrando entre $0$ y $t$ se obtiene

$$\frac{1}{y(t)} \ge \frac{1}{y(0)} - \frac{C}{\nu^3}\int_0^t y(s)\, ds \ge \frac{1}{y(0)} - \frac{C E_0}{\nu^4}.$$

Obsérvese que ambos términos tienen la misma dimensión física ($T^2 L^{-3}$) y que esta única desigualdad reproduce dos resultados clásicos de Leray (1934). En primer lugar, si el dato inicial es suficientemente pequeño en el producto adimensional e invariante de escala

$$\|u_0\|_{L^2}\|\nabla u_0\|_{L^2} < c\nu^2,$$

entonces $1/y(t)$ permanece estrictamente positivo para todo $t > 0$ y la regularidad global está garantizada. En segundo lugar, incluso para datos iniciales arbitrariamente grandes, como la integral $\int_0^\infty y(s)\, ds$ converge, su cola $\int_{t_0}^\infty y(s)\, ds$ termina por caer por debajo de $\nu^3 / (C y(t_0))$ para algún instante $t_0$, a partir del cual la solución vuelve a ser suave para siempre. Toda la dificultad del problema reside en la ventana finita de tiempos donde, con datos grandes, el término sustractivo puede alcanzar a $1/y(0)$ y permitir que $y(t)$ diverja antes de que la disipación agote la energía disponible.

Una forma alternativa de calibrar cuánto nos falta consiste en sustituir el laplaciano por un operador hiperdisipativo $-\nu (-\Delta)^\alpha u$. El reescalado compatible pasa a ser $u_\lambda(x, t) = \lambda^{2\alpha - 1} u(\lambda x, \lambda^{2\alpha} t)$, bajo el cual la energía en $\mathbb{R}^3$ transforma como $E(u_\lambda) = \lambda^{4\alpha - 5} E(u)$. El umbral crítico se alcanza en $\alpha = 5/4$, régimen en el que Lions (1969) demostró la regularidad global. Al fluido físico ($\alpha = 1$) le falta exactamente un cuarto de derivada en el término disipativo para quedar cubierto por el análisis energético.

### 3.3. La barrera de Tao: insuficiencia del análisis armónico abstracto

Durante mucho tiempo resultó natural suponer que la brecha de supercriticidad era un artefacto de estimaciones demasiado gruesas y que descomposiciones más finas por bandas diádicas de frecuencias (análisis de Littlewood-Paley) acabarían por reducir el exponente efectivo. El resultado de Tao (2016) mostró de manera concluyente que esa estrategia no puede prosperar por sí sola.

Tao sustituyó el operador bilineal real $B(u, u) = -\mathbb{P}((u \cdot \nabla) u)$ por un operador promediado $\tilde{B}(u, u)$ construido mediante rotaciones y modulaciones en el espacio de frecuencias. El sistema resultante mantiene intactas todas las propiedades estructurales que intervienen en las demostraciones estándar de análisis armónico: tiene idéntica simetría de escala, el mismo término disipativo $\nu \Delta u$, las mismas estimaciones bilineales por capas diádicas y la cancelación exacta de energía $\langle \tilde{B}(u, u), u \rangle = 0$. Pese a ello, Tao demostró que esta ecuación promediada admite soluciones suaves de energía finita que explotan en tiempo finito mediante una cascada autoorganizada que transfiere paquetes de energía de una escala a la siguiente con tiempos de tránsito decrecientes en progresión geométrica.

La consecuencia es clara: cualquier argumento que trate la no linealidad únicamente a través de la identidad de energía, la invarianza de escala y cotas abstractas en espacios de Fourier se aplica por igual al modelo de Tao, luego no puede demostrar la regularidad global del verdadero sistema de Navier-Stokes. Una prueba afirmativa tendrá que explotar propiedades genuinas del transporte físico $(u \cdot \nabla) u$ (como la geometría del campo de vorticidad o la preservación lagrangiana en el límite no viscoso) que quedan destruidas al promediar en frecuencias.

### 3.4. Por qué tampoco ha aparecido una singularidad

Visto que la energía no impide el colapso y que un modelo muy próximo en espacio de frecuencias sí explota, cabe preguntarse por qué tampoco se ha construido un contraejemplo suave para las ecuaciones reales en $\mathbb{R}^3$. La razón parece residir en que la propia dinámica incompresible introduce mecanismos geométricos que amortiguan el estiramiento de vórtices.

Dado que $\nabla \cdot u = 0$, la traza del tensor de deformación se anula, de modo que sus autovalores reales $\lambda_1 \ge \lambda_2 \ge \lambda_3$ cumplen $\lambda_1 + \lambda_2 + \lambda_3 = 0$. Sostener un crecimiento explosivo en $\int \omega^T S \omega\, dx$ exige que la vorticidad se mantenga fuertemente alineada con el autovector correspondiente al mayor autovalor positivo $\lambda_1$ a lo largo de una sucesión cada vez más estrecha de escalas. No obstante, tanto los análisis geométricos de agotamiento de la no linealidad (basta recordar que un filamento de vorticidad recto no induce estiramiento sobre sí mismo, y que existen criterios que garantizan regularidad si la dirección unitaria $\omega/|\omega|$ varía con suficiente suavidad; véase Constantin y Fefferman, 1993) como las simulaciones numéricas directas de turbulencia muestran que $\omega$ tiende a alinearse preferentemente con el autovector intermedio $\lambda_2$, mucho menos eficaz para amplificar la enstrofía.

A esto se suma una obstrucción rígida sobre los perfiles de explosión más simples. Leray (1934) propuso buscar singularidades mediante soluciones exactamente autosimilares de la forma $u(x, t) = (2a(T - t))^{-1/2} U(x / \sqrt{2a(T - t)})$. Sin embargo, Nečas, Růžička y Šverák (1996) probaron que no existen soluciones no triviales de este tipo con perfil $U \in L^3(\mathbb{R}^3)$, resultado extendido poco después por Tsai (1998) a perfiles en $L^p(\mathbb{R}^3)$ para $p > 3$ y con estimaciones locales de energía. Si el sistema de Navier-Stokes en $\mathbb{R}^3$ desarrolla alguna vez una singularidad a partir de datos suaves, tendrá que hacerlo mediante un mecanismo considerablemente más complejo (discretamente autosimilar o basado en una cascada multiescala inestable) capaz de esquivar simultáneamente la regularización viscosa y el agotamiento geométrico del estiramiento de vórtices.

## 4. Observación final

En ambos casos el análisis dimensional y de escala basta para situar la dinámica en un régimen supercrítico donde los controles globales conocidos dejan de operar al tender a escalas arbitrariamente pequeñas. En gravedad cuántica esa situación exige abandonar la cuantización perturbativa sobre un fondo métrico fijo, con la dificultad añadida de carecer de contraste experimental en la escala de Planck. En las ecuaciones de Navier-Stokes en $\mathbb{R}^3$, el modelo está completamente determinado, pero el problema sigue abierto entre la insuficiencia probada de los métodos energéticos puros y la resistencia geométrica del flujo incompresible a organizar una cascada singular sostenida.

## Referencias

- Constantin, P. y Fefferman, C. (1993). Direction of vorticity and the problem of global regularity for the Navier-Stokes equations. *Indiana University Mathematics Journal*, 42(3), 775–789.
- Escauriaza, L., Seregin, G. y Šverák, V. (2003). $L_{3,\infty}$-solutions of the Navier-Stokes equations and backward uniqueness. *Russian Mathematical Surveys*, 58(2), 211–250.
- Goroff, M. H. y Sagnotti, A. (1986). The ultraviolet behavior of Einstein gravity. *Nuclear Physics B*, 266(3–4), 709–736.
- Leray, J. (1934). Sur le mouvement d'un liquide visqueux emplissant l'espace. *Acta Mathematica*, 63(1), 193–248.
- Lions, J.-L. (1969). *Quelques méthodes de résolution des problèmes aux limites non linéaires*. Dunod, París.
- Nečas, J., Růžička, M. y Šverák, V. (1996). On Leray's self-similar solutions of the Navier-Stokes equations. *Acta Mathematica*, 176(2), 283–294.
- Tao, T. (2016). Finite time blowup for an averaged three-dimensional Navier-Stokes equation. *Journal of the American Mathematical Society*, 29(3), 601–674.
- 't Hooft, G. y Veltman, M. (1974). One-loop divergencies in the theory of gravitation. *Annales de l'Institut Henri Poincaré A*, 20(1), 69–94.
- Tsai, T.-P. (1998). On Leray's self-similar solutions of the Navier-Stokes equations satisfying local energy estimates. *Archive for Rational Mechanics and Analysis*, 143(1), 29–51.
