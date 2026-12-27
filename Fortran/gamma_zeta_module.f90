module gamma_zeta_module
! gamma_zeta_module provides functions for computing 
! (i) the Riemann zeta function zeta(s) and its derivative zeta'(s)
! (ii) the logarithm of the Gamma function and the digamma function psi(s)=Gamma'(s)/Gamma(s) 
! for complex values of s
! -------------------------------------------------------------------------
! Author: Alexey Kuznetsov, with the help of ChatGPT (OpenAI)
! York University, Toronto, Canada
! Website: https://kuznetsovmath.ca/
! Email: akuznets@yorku.ca
!
! Created: 28-Nov-2025
! Last updated: 26-December-2026
!
! License: BSD 3-Clause (https://opensource.org/licenses/BSD-3-Clause)
!--------------------------------------------------------------------------
    implicit none
    private
    public :: Riemann_zeta, Riemann_zeta_prime, ln_gamma, psi

    integer, parameter :: qp=selected_real_kind(33,4931)
    real(qp), parameter :: one=1.0_qp, pi=4*atan(one), ln2pi=log(2*pi)
    complex(qp), parameter :: ii=(0.0_qp,one)
    real(qp), parameter :: switch_height=400.0_qp, max_height=2.8e19_qp
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Precomputed parameters for ln_gamma and psi.
    complex(qp), parameter :: c(1:10)=&
    (/(5.24616021279591452486366931886507231e-18_qp,-7.28858517089204357378285631098968017e-19_qp),&
    (-1.03645727946895950202973370696517980e-14_qp,-4.91235660742904730225402198655414545e-16_qp),&
    (2.83116216383233958589589637252505638e-12_qp,1.77570368606396873629631397951997996e-12_qp),&
    (-1.40944973572617784675246296142057149e-10_qp,-3.53502539895230844271539953919813180e-10_qp),&
    (-5.20787854697287794169176796369336582e-9_qp,1.94617502015990090067084029863278257e-8_qp),&
    (3.47966411442394778440342480541775312e-7_qp,-3.33535383403921029829086583875030695e-7_qp),&
    (-3.18843642498486831790083135535258358e-6_qp,-1.82958014796132699877266562780625476e-6_qp),&
    (-5.57562016424223636703328227099497974e-5_qp,4.92679042937267561935689700370687005e-5_qp),&
    (1.38643273928272474218148558674608392e-3_qp,4.83806934765748596342211686330260287e-4_qp),&
    (-1.59803102233662871107318165146306651e-2_qp,-1.52516955883481628555080732879825731e-2_qp)/)
    real(qp), parameter :: c_r(10) = [ &
        8.38343225530011439082309752725882187e-2_qp, -6.74430082338650078957962313610703220e-2_qp, &
        -2.70213900992268839762892525434748157e-2_qp, 1.57803808804528694981326494005746286e-2_qp, &
        2.33954804824275664453236597530851904e-2_qp, 2.52284396609808043688885398749700275e-2_qp, &
        2.30809809521001645590635555499840879e-2_qp, 1.83501055870866307420764135274564410e-2_qp, &
        1.21423902396302907922628772466779253e-2_qp, 5.29059031423024471955612225192891902e-3_qp ]
    complex(qp), parameter :: lambda_c(1:10)=&
    (/(6.02971195313860842539370931670450114_qp,6.11437996129723446402665525970436514_qp),&
    (5.56804054759171092241042892117635281_qp,4.85457153733643031933210712482122880_qp),&
    (5.15844569491674055604349517690042181_qp,3.90327112121204740598345590376013661_qp),&
    (4.76871586259457801768396785533919680_qp,3.12556145061703120318850853810674408_qp),&
    (4.38341245174507563739820419799248207_qp,2.47337891615845342867937611036767555_qp),&
    (3.99133784291107400227962001230393159_qp,1.94137541852531086840355444808637554_qp),&
    (3.66958804329562827823962808418181359_qp,1.56236796729048577916994524331369589_qp),&
    (3.46159050180126136182926728376695136_qp,1.12410611018322832754089391206660747_qp),&
    (3.15765276731885888010820360687494277_qp,6.55786691120793104689870709013343090e-1_qp),&
    (2.76850563819759711075932558400262024_qp,2.34600416035934699487584444243166950e-1_qp)/)
    real(qp), parameter :: lambda_r(10) = [ &
        2.18124521405284135318527507076287705_qp, 1.84252251506495844651969378580123083_qp, &
        1.65768924207144731540686634527932492_qp, 1.36817642421453973550980633810027734_qp, &
        1.25980243023253236269819828718601771_qp, 1.17271186374413119803174350058265146_qp, &
        1.10507741943276034796403254535216293_qp, 1.05533682765507104656603577401315009_qp, &
        1.02210293012682038807462088453101857_qp, 1.00414527528635943285444465013050254_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! 40-point quadrature. Store only nodes with positive real part.
! The other 20 nodes are -lambda with the same weights.
    complex(qp), parameter :: lambda(20) = [ &
        (2.269041991026940984448882382338893331859e0_qp,-2.149198992403596642015402720729230769497e0_qp), &
        (2.076381878554175100857579809286830621912e0_qp,-1.958974093307178400258199241618653168716e0_qp), &
        (1.916196652774758512526806264675390624146e0_qp,-1.801218953750082370023671879858688755575e0_qp), &
        (1.772656064181587209977359533155991695440e0_qp,-1.660213602178049564501659936540188719863e0_qp), &
        (1.639722528370420848039172374942715149695e0_qp,-1.529969465858972059803033764528721207869e0_qp), &
        (1.514285379904024531317733141543322835564e0_qp,-1.407410376286739405961290451360065604665e0_qp), &
        (1.394475593425771406284718723766412322056e0_qp,-1.290699049110381692937876370509848338168e0_qp), &
        (1.279056215393583152551116906734599232568e0_qp,-1.178631841207766073667498137813582693698e0_qp), &
        (1.167151337905713189700818789832856489898e0_qp,-1.070368145364333261212909902086164396000e0_qp), &
        (1.058110457297960406365988534354650783985e0_qp,-9.652909539823967455426622818735432295779e-1_qp), &
        (9.514382020738255989157576454167244430967e-1_qp,-8.629284848120217725937011758987482031391e-1_qp), &
        (8.467611373934904158006877267486523254651e-1_qp,-7.629117286937898630286207292476215859687e-1_qp), &
        (7.438161818540037061417899976002682881751e-1_qp,-6.649620477194898661180726790058087032707e-1_qp), &
        (6.424447339975547028395381793412151056109e-1_qp,-5.689124605306390975135898599792773707808e-1_qp), &
        (5.425639763172602275703512885513589680480e-1_qp,-4.747684467289458976275227561671066898213e-1_qp), &
        (4.440561059755731049049734640818911612327e-1_qp,-3.827918314740145829157761267381071647147e-1_qp), &
        (3.465057226876139603917395407863537648336e-1_qp,-2.934827901266480453293310499443234176881e-1_qp), &
        (2.489530097589467283178278763873155373577e-1_qp,-2.071774892823321661038868458122404041902e-1_qp), &
        (1.503010218082667588906682267380451204080e-1_qp,-1.234011770012529649304857166023250077640e-1_qp), &
        (5.029310525531327399692284516612020208301e-2_qp,-4.100736166283061864076858465108389365820e-2_qp) ]
    complex(qp), parameter :: omega(20) = [ &
        (4.601224869298292449612503717864808396464e-18_qp,-1.146060303034836469116493408201890650302e-17_qp), &
        (-1.115157607017159832004560088354750677945e-16_qp,-2.822417994853938301411131786185968025379e-15_qp), &
        (-7.408519337476028335947734157502831812144e-14_qp,-1.811675788213885748422282683955419742796e-13_qp), &
        (-4.411204636170920145110016377073969222509e-12_qp,-5.239767071668269022629546013415426654297e-12_qp), &
        (-1.243012440658616531423143445760914539339e-10_qp,-8.196327142862174307781098451629635722515e-11_qp), &
        (-2.137649898417544844224193897427495088845e-9_qp,-6.876532912152097568992958659526597534393e-10_qp), &
        (-2.511335670696998325919501294402666838997e-8_qp,-1.296304261725200432476458066579898288666e-9_qp), &
        (-2.145195526839680641114974534547299848897e-7_qp,4.323378969082516547396586423475616818626e-8_qp), &
        (-1.381572820296657189917395403684708529523e-6_qp,6.538571416611923437001916997574622680080e-7_qp), &
        (-6.830284399190696417136450178783050302441e-6_qp,5.514777357362053004347962363540837720563e-6_qp), &
        (-2.588112354729692538375037051409976255037e-5_qp,3.339695601717700417256435913214872587215e-5_qp), &
        (-7.225238889118913572691939955430213202048e-5_qp,1.572762504100966219490935156023103628885e-4_qp), &
        (-1.233844614826170055304867386307903376757e-4_qp,5.987792527175559062743442121749338104935e-4_qp), &
        (5.214676587770083633133121929241611274952e-5_qp,1.880503161742895158736774213244103119702e-3_qp), &
        (1.351895064468925684028001087671038257915e-3_qp,4.885154397681981834675119476867853649430e-3_qp), &
        (6.041999324367334912001679886258351836869e-3_qp,1.025325455362107913493616985347340828558e-2_qp), &
        (1.739852181666823028956982783375730451510e-2_qp,1.636265271278958858448528350785821994326e-2_qp), &
        (3.550701371157397257896434142733960806945e-2_qp,1.819793374946473564684094373469248714676e-2_qp), &
        (5.333981113930186745957877308185546855175e-2_qp,1.333245730560388270089981901533325064750e-2_qp), &
        (6.331527920486536992546020025099900930456e-2_qp,7.515686566370005134405345697943647094974e-3_qp) ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! Euler-Maclaurin coefficients b(k) = B_{2k}/(2k)!
    real(qp), parameter :: b(40) = [ &
        one/12, -one/720, one/30240, -one/1209600, one/47900160, &
        -691.0_qp/1307674368000.0_qp, one/74724249600.0_qp, -3617.0_qp/10670622842880000.0_qp, &
        8.586062056277844564135905450425627134e-15_qp, -2.174868698558061873041516423865917900e-16_qp, &
        5.509002828360229515202652608902254878e-18_qp, -1.395446468581252334070768626406354976e-19_qp, &
        3.534707039629467471693229977803799215e-21_qp, -8.953517427037546850402611318112741052e-23_qp, &
        2.267952452337683060310950738868166063e-24_qp, -5.744790668872202445263881987607018400e-26_qp, &
        1.455172475614864901866264867271329336e-27_qp, -3.685994940665310178181782479908660374e-29_qp, &
        9.336734257095044672032555152785623295e-31_qp, -2.365022415700629934559635196369838240e-32_qp, &
        5.990671762482134304659912396819657826e-34_qp, -1.517454884468290261710813135864718932e-35_qp, &
        3.843758125454188232229445290990232106e-37_qp, -9.736353072646691035267621279250454181e-39_qp, &
        2.466247044200680957106400280288842886e-40_qp, -6.247076741820743693148756794723368692577e-42_qp, &
        1.582403024464491429751081706828763940329e-43_qp, -4.008273685948935968530012190521982662681e-45_qp, &
        1.015307585556955631163071394537876232707e-46_qp, -2.571804158241871749924819409764454885573e-48_qp, &
        6.514456035233814931558434858641858023142e-50_qp, -1.650130990689652455506098780479323009188e-51_qp, &
        4.179830628539475894850187234709407032931e-53_qp, -1.058763466770290877027042024279117287335e-54_qp, &
        2.681879191260770666140984858841510339769e-56_qp, -6.793279351107421209527180299533894611895e-58_qp, &
        1.720757761668140490536349940758230664282e-59_qp, -4.358730329348893843400199849773161109128e-61_qp, &
        1.104079290368466675083839597644427323087e-62_qp, -2.796665513378134507204793753118626553864e-64_qp ]
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains

    function Riemann_zeta(s) result(z)
        complex(qp), intent(in) :: s
        complex(qp) :: z, pair(2)
        pair=evaluate_zeta(s,.false.)
        z=pair(1)
    end function Riemann_zeta

    function Riemann_zeta_prime(s) result(pair)
        ! pair(1) = zeta(s), pair(2) = zeta'(s).
        complex(qp), intent(in) :: s
        complex(qp) :: pair(2)
        pair=evaluate_zeta(s,.true.)
    end function Riemann_zeta_prime

    function evaluate_zeta(s,want_prime) result(f)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), right(2)
        real(qp) :: nan
        logical :: invalid
        ! The height limit keeps floor(sqrt(|t|/(2*pi))) in a signed 32-bit integer.
        invalid=.not.ieee_is_finite(s%re) .or. .not.ieee_is_finite(s%im)
        if (.not.invalid) invalid=abs(s%im)>max_height .or. s==one
        if (invalid) then
            nan=ieee_value(one,ieee_quiet_nan)
            f=cmplx(nan,nan,qp)
            return
        end if

        if (abs(s%im)<0.01_qp) then
            if (abs(s)<0.01_qp) then
                f=Taylor_series(s,want_prime)
                return
            end if
            if (s%im==0 .and. s%re<0 .and. mod(s%re,2.0_qp)==0) then
                ! zeta'(-2k) = (-1)^k (2k)! zeta(2k+1) / (2*(2*pi)^(2k)).
                f=0
                if (.not.want_prime) return
                right=regular_zeta(1-s,.false.)
                f(2)=0.5_qp*exp(real(ln_gamma_half_plane(1-s),qp)+s%re*ln2pi)*right(1)%re
                if (mod(s%re,4.0_qp)/=0) f(2)=-f(2)
                return
            end if
        end if
        f=regular_zeta(s,want_prime)
    end function evaluate_zeta

    function reflection_factor(s,want_prime) result(chi)
        ! chi(s)=2*(2*pi)^(s-1)*Gamma(1-s)*sin(pi*s/2), Re(s)<1/2.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: chi(2), log_factor, u, factor
        real(qp) :: d, k

        chi(2)=0
        if (abs(s%im)<200) log_factor=ln2pi*(s-1)+ln_gamma_half_plane(1-s)
        if (abs(s%im)<26) then
            ! Reduce the real argument and avoid dividing by a small sine.
            k=anint(s%re/2)
            u=(pi/2)*cmplx(s%re-2*k,s%im,qp)
            factor=2*exp(log_factor)
            if (mod(k,2.0_qp)/=0) factor=-factor
            chi(1)=factor*sin(u)
            if (want_prime) chi(2)=chi(1)*(ln2pi-psi_half_plane(1-s))+factor*(pi/2)*cos(u)
            return
        end if

        ! The omitted exponential has modulus at most exp(-26*pi).
        d=sign(one,s%im)
        if (abs(s%im)<200) then
            chi(1)=d*ii*exp(log_factor-d*(pi/2)*ii*s)
        else if (s%im>0) then
            chi(1)=chi_upper(s)
        else
            chi(1)=conjg(chi_upper(conjg(s)))
        end if
        if (want_prime) chi(2)=chi(1)*(ln2pi-d*(pi/2)*ii-psi_half_plane(1-s))
    end function reflection_factor

    function regular_zeta(s,want_prime) result(f)
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), g(4), z, chi(2)
        real(qp) :: direct_length, competing_length, t
        integer :: n

        ! Use the same method at s and 1-s. The one-sum methods need Re(z)>=1/2.
        z=s
        if (s%re<0.5_qp) z=1-s
        t=abs(s%im)
        if (t<switch_height) then
            ! Euler-Maclaurin cutoff with 40 Bernoulli coefficients.
            n=15+int(2*t)/5
            competing_length=n
        else
            ! Estimate the extra work for two corrections and a shared M**(-s).
            n=floor(sqrt(t/(2*pi)))
            competing_length=n+960
        end if

        ! For the derivative, use the scale of its first term, log(2)*2**(-Re(z)).
        direct_length=huge(one)
        if (z%re>4) direct_length=merge(2,1,want_prime)*exp(merge(78,75,want_prime)/(z%re-1))

        if (direct_length<competing_length .and. direct_length<=real(huge(0)-2,qp)) then
            g=main_sums(z,max(2,ceiling(direct_length)),want_prime,.false.)
            f=g(1:2)
        else if (t<switch_height) then
            f=euler_maclaurin(z,n,want_prime)
        else
            ! The two-sum formula applies directly on both sides of the critical line.
            if (s%im>0) then
                f=zeta_40(s,n,want_prime)
            else
                f=conjg(zeta_40(conjg(s),n,want_prime))
            end if
            return
        end if

        if (s%re<0.5_qp) then
            chi=reflection_factor(s,want_prime)
            if (want_prime) f(2)=chi(2)*f(1)-chi(1)*f(2)
            f(1)=chi(1)*f(1)
        end if
    end function regular_zeta

    function Taylor_series(s,want_prime) result(f)
        ! Taylor expansion of zeta(s)-1/(s-1) at s=0, with derivative.
        complex(qp), intent(in) :: s
        logical, intent(in) :: want_prime
        complex(qp) :: f(2)
        integer :: k
        real(qp), parameter :: a(0:12) = [ 0.5_qp, &
            8.10614667953272582196702635943823843e-2_qp, -3.17822795429242560505001336498022119e-3_qp, &
            -7.85194477042407960176802227729143456e-4_qp, 1.20700499428835042199186344124721842e-4_qp, &
            -1.94089632045603779988198163183913663e-6_qp, -1.30114601395962431150487297976478201e-6_qp, &
            1.68615826389220069782941984547082385e-7_qp, -5.76467597994939441606374162706121810e-9_qp, &
            -9.11016489231416570921867354622218771e-10_qp, 1.49700759419011373520720083150847656e-10_qp, &
            -9.40689566566617690964790248200256190e-12_qp, -4.09258263041583154762866605291246775e-14_qp ]
        ! Extended Horner scheme for the polynomial and its derivative.
        f(1)=a(ubound(a,1))
        f(2)=0
        do k=ubound(a,1)-1,0,-1
            if (want_prime) f(2)=f(1)+s*f(2)
            f(1)=a(k)+s*f(1)
        end do
        f(1)=f(1)+1/(s-1)
        if (want_prime) f(2)=f(2)-1/(s-1)**2
    end function Taylor_series

    function euler_maclaurin(s,n,want_prime) result(f)
        ! DLMF 25.2.10. Differentiate the rising factorial by the product rule.
        complex(qp), intent(in) :: s
        integer, intent(in) :: n
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), p, dp, z, w, g(4)
        integer :: k
        real(qp) :: inv_n2, logn

        inv_n2=one/real(n,qp)**2
        ! Factor out s/n. In each step p <- b(k) + w*p/n**2, with dw/ds = 2*z-1.
        p=b(size(b))
        dp=0
        do k=size(b)-1,1,-1
            z=s+2*k
            w=(z-1)*z
            if (want_prime) dp=(w*dp+(2*z-1)*p)*inv_n2
            p=b(k)+w*p*inv_n2
        end do
        f(1)=s*p/n
        f(2)=0
        if (want_prime) f(2)=(p+s*dp)/n
        logn=log(real(n,qp))
        w=exp(-s*logn)
        f(1)=w*(f(1)+0.5_qp+n/(s-1))
        if (want_prime) f(2)=-logn*f(1)+w*(f(2)-n/(s-1)**2)
        g=main_sums(s,n-1,want_prime,.false.)
        f=f+g(1:2)
    end function euler_maclaurin

    function zeta_40(s,n,want_prime) result(f)
        ! Zeta specialization of the quadrature in A. Kuznetsov,
        ! Simple and accurate approximations to Dirichlet L-functions,
        ! https://arxiv.org/abs/2610.10595, equations (4)-(6).
        ! The supplied weights include the normalization. Differentiate at fixed N.
        complex(qp), intent(in) :: s
        integer, intent(in) :: n
        logical, intent(in) :: want_prime
        complex(qp) :: f(2), g(4), chi, dchi, w, first(2), second(2), &
            lp(20), lm(20), shift(20)
        real(qp) :: m, logm

        m=real(n,qp)+0.5_qp
        logm=log(m)
        g=main_sums(s,n,want_prime,.true.)

        chi=chi_upper(s)
        if (want_prime) dchi=chi*(ln2pi+ii*(pi/2)-psi_half_plane(s))

        lp=log(1+ii*lambda/m)
        lm=log(1-ii*lambda/m)
        shift=2*pi*m*lambda

        w=(-1)**n*exp(-s*logm)
        first=w*correction(s)
        if (s%re==0.5_qp) then
            second=conjg(first)
        else
            second=(1/(m*w))*conjg(correction(1-conjg(s)))
        end if

        g(1)=g(1)-first(1)
        g(3)=g(3)-second(1)

        f(1)=g(1)+chi*g(3)
        f(2)=0

        if (want_prime) then
            ! Apply the product rule after scaling to preserve the rounding order.
            ! The argument 1-conjg(s) reverses the sign in g(4).
            first(2)=first(2)-logm*first(1)
            second(2)=second(2)-logm*second(1)
            g(2)=g(2)-first(2)
            g(4)=g(4)+second(2)
            f(2)=g(2)+dchi*g(3)+chi*g(4)
        end if

    contains

        function correction(z) result(p)
            complex(qp), intent(in) :: z
            complex(qp) :: p(2), ep(20), em(20)

            ep=exp(-shift-z*lp)
            em=exp( shift-z*lm)
            p(1)=sum(omega*(ep+em))
            p(2)=0
            if (want_prime) p(2)=-sum(omega*(lp*ep+lm*em))
        end function correction

    end function zeta_40

    function chi_upper(s) result(chi)
        ! In the quadrature region, combine Stirling's formula with log(chi)
        ! so the two real terms of size pi*t/2 cancel before evaluation.
        ! Write log(-i*s/(2*pi*e)) = q + log(z), with q integral and z near 1.
        ! The large phase -q*aint(t) is then exact in binary128. A single
        ! rounded phase of size t*log(t) would lose several additional bits.
        complex(qp), intent(in) :: s
        complex(qp) :: chi, z, delta
        real(qp) :: q, whole
        q=anint(log(s%im)-ln2pi-1)
        whole=aint(s%im)
        z=(-ii*s)/(2*pi*exp(q+1))
        delta=cmplx(s%re-0.5_qp,s%im-whole,qp)
        chi=exp(-ii*(q*whole))*exp(0.5_qp+ii*(pi/4)-q*delta-(s-0.5_qp)*log(z)-stirling_tail(s))
    end function chi_upper

    function main_sums(s,x,want_prime,want_dual) result(f)
        ! f(1:2) = sum n^(-s) and its s-derivative, 1 <= n <= x.
        ! f(3:4) = sum n^(s-1) and its s-derivative when want_dual is set.
        complex(qp), intent(in) :: s
        integer, intent(in) :: x
        logical, intent(in) :: want_prime, want_dual
        complex(qp) :: f(4)

        ! The table must contain every odd prime up to its last entry.
        integer, parameter :: primes(*)=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59, &
            61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137, &
            139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227, &
            229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313, &
            317,331,337,347,349,353,359,367,373,379,383,389,397,401,409,419, &
            421,431,433,439,443,449,457,461,463,467,479,487,491,499,503,509, &
            521,523,541,547,557,563,569,571,577,587,593,599,601,607,613,617, &
            619,631,641,643,647,653,659,661,673,677,683,691,701,709,719,727, &
            733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,829, &
            839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,947, &
            953,967,971,977,983,991,997]
        integer, parameter :: num_primes=size(primes), max_power=bit_size(0)-2
        real(qp), parameter :: ln2=log(2.0_qp), logp(num_primes)=log(real(primes,qp))
        complex(qp) :: up(num_primes), vp(num_primes), u, v, u2

        ! Column 1 holds n**(-s), column 2 holds n**(s-1). Group odd n by
        ! the largest a such that 2**a * n <= x. The weights are log(n).
        complex(qp) :: terms(0:max_power,2), weighted(0:max_power,2)
        integer :: k, m, amax
        real(qp) :: lm
        logical :: compute_dual

        f=0
        if (x<1) return
        compute_dual=want_dual .and. s%re/=0.5_qp
        amax=bit_size(x)-1-leadz(x)
        terms=0
        if (want_prime) weighted=0

        ! Generate odd products by largest prime. combine supplies n=1.
        do k=1,num_primes
            if (primes(k)>x) exit
            up(k)=exp(-s*logp(k))
            if (compute_dual) vp(k)=1/(primes(k)*up(k))
            call add_odd(x/primes(k),k,up(k),vp(k),logp(k))
        end do

        ! Remaining odd parts start with m>1 having no listed prime factor.
        ! Trial division may stop at sqrt(m) since the primes are consecutive.
        cofactors: do m=primes(num_primes)+2,x,2
            do k=1,num_primes
                if (primes(k)**2>m) exit
                if (mod(m,primes(k))==0) cycle cofactors
            end do
            lm=log(real(m,qp))
            u=exp(-s*lm)
            if (compute_dual) v=1/(m*u)
            call add_odd(x/m,num_primes,u,v,lm)
        end do cofactors

        ! Differentiate n**(-s) with a minus sign. On the critical line
        ! the dual sum and its derivative follow by conjugation.
        u2=exp(-ln2*s)
        call combine(u2,1,f(1),f(2))
        f(2)=-f(2)
        if (compute_dual) then
            call combine(1/(2*u2),2,f(3),f(4))
        else if (want_dual) then
            f(3)=conjg(f(1))
            f(4)=-conjg(f(2))
        end if

    contains

        recursive subroutine add_odd(q,last,term,dual,logn)
            ! q=floor(x/n). For a new factor p, floor(x/(n*p)) equals q/p
            ! in integer arithmetic. Each step divides q by at least 3.
            integer, intent(in) :: q,last
            complex(qp), intent(in) :: term,dual
            real(qp), intent(in) :: logn
            complex(qp) :: next_dual
            real(qp) :: next_log
            integer :: a,j

            a=bit_size(q)-1-leadz(q)
            terms(a,1)=terms(a,1)+term
            if (want_prime) weighted(a,1)=weighted(a,1)+logn*term
            if (compute_dual) then
                terms(a,2)=terms(a,2)+dual
                if (want_prime) weighted(a,2)=weighted(a,2)+logn*dual
            end if
            if (q<3) return ! No further odd prime factor is possible.
            ! The next prime cannot exceed the previous one. This avoids duplicates.
            next_dual=0
            next_log=0
            do j=1,last
                if (primes(j)>q) exit
                if (compute_dual) next_dual=dual*vp(j)
                if (want_prime) next_log=logn+logp(j)
                call add_odd(q/primes(j),j,term*up(j),next_dual,next_log)
            end do
        end subroutine add_odd

        subroutine combine(r,col,total,log_total)
            complex(qp), intent(in) :: r
            integer, intent(in) :: col
            complex(qp), intent(out) :: total,log_total
            complex(qp) :: tail,log_tail
            integer :: a

            ! Only n=1 reaches amax. Start Horner's rule with its contribution.
            tail=1
            total=1
            log_tail=0
            log_total=0
            do a=amax-1,0,-1
                tail=tail+terms(a,col)
                if (want_prime) then
                    log_tail=log_tail+weighted(a,col)
                    log_total=log_tail+r*(log_total+ln2*total)
                end if
                total=tail+r*total
            end do
        end subroutine combine
    end function main_sums

    function stirling_tail(z) result(f)
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        real(qp), parameter :: d1=one/12, d2=-one/360, d3=one/1260,&
            d4=-one/1680, d5=one/1188, d6=-691.0_qp/360360, d7=one/156
        w=z**(-2)
        f=(d1+w*(d2+w*(d3+w*(d4+w*(d5+w*(d6+w*d7))))))/z
    end function stirling_tail

    function ln_gamma_half_plane(z) result(f)
    ! Computes the logarithm of the Gamma function in the half-plane Re(z)>=0.5
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        if (abs(z)>200) then  ! use Stirling's asymptotic formula
            f=(z-0.5_qp)*log(z)-z+ln2pi/2+stirling_tail(z)
            return
        end if
        w=merge(z-1,z,z%re>=1.5_qp)
        f=sum(c/(w+lambda_c)+conjg(c)/(w+conjg(lambda_c))+c_r/(w+lambda_r)) &
            +(w+0.5_qp)*log(w+1)-(w+1)+ln2pi/2
        if (z%re<1.5_qp) f=f-log(z)
    end function ln_gamma_half_plane
    
    function ln_gamma(z) result(f)
    ! f=ln_gamma(z)  Computes the logarithm of the Gamma function in the entire complex plane to relative accuracy 10^{-33} 
        complex(kind=qp), intent(in)    :: z
        complex(kind=qp)                :: f
        real(kind=qp)                   :: d
        if (z%re>=0.5) then
            f=ln_gamma_half_plane(z)
        else   ! use reflection formula
            d=sign(one,z%im)
            f=ln2pi-ln_gamma_half_plane(1-z)+d*pi*ii*(z-0.5)
            if (abs(z%im)<13) f=f-log(1-exp(2*d*pi*ii*z))
        end if      
    end function ln_gamma   

    function psi_half_plane(z) result(f)
    ! psi(z)=Gamma'(z)/Gamma(z). Negative real parts occur only in the large-height quadrature region.
        complex(qp), intent(in) :: z
        complex(qp) :: f, w
        real(qp), parameter :: q1=one/12, q2=-one/120, q3=one/252,&
                  q4=-one/240, q5=one/132, q6=-691.0_qp/32760, q7=one/12, q8=3617.0_qp/8160
        if (abs(z)>200) then  ! use asymptotic formula 5.11.2 in https://dlmf.nist.gov/5.11
            w=z**(-2)
            f=log(z)-0.5_qp/z-w*(q1+w*(q2+w*(q3+w*(q4+w*(q5+w*(q6+w*(q7-w*q8)))))))
            return
        end if
        w=merge(z-1,z,z%re>=1.5_qp)
        f=-sum(c/(w+lambda_c)**2+conjg(c)/(w+conjg(lambda_c))**2+c_r/(w+lambda_r)**2) &
            +log(w+1)-0.5_qp/(w+1)
        if (z%re<1.5_qp) f=f-1/z
    end function psi_half_plane
    
    function psi(z) result(f)
    ! f=psi(z)  Computes the digamma function psi(z)=Gamma'(z)/Gamma(z) in the entire complex plane      
        complex(kind=qp), intent(in)    :: z
        complex(kind=qp)                :: f
        if (z%re>=0.5) then
            f=psi_half_plane(z)
        else   ! use reflection formula
            if (abs(z%im)<13) then
                f=psi_half_plane(1-z)-pi/tan(pi*z)
            else
                f=psi_half_plane(1-z)+sign(one,z%im)*pi*ii
            end if
        end if      
    end function psi    

end module gamma_zeta_module
