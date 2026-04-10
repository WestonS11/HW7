#region imports
import sys
from ThermoStateCalc import Ui__frm_StateCalculator
from pyXSteam.XSteam import XSteam
from PyQt5.QtWidgets import QWidget, QApplication
from UnitConversion import UC
from scipy.optimize import fsolve
#endregion

#region class definitions
class thermoSatProps:
    def __init__(self, p=None, t=None, SI=True):
        '''
        This is a class to compute the thermodynamic properties of water as:
        1. saturated liquid
        2. two-phase
        3. saturated vapor
        4. superheated vapor
        :param p: pressure in appropriate units
        :param t: temperature in appropriate units
        :param SI: boolean True=SI units, False = English units
        '''
        self.steamTable=XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)
        if(p is not None):
            self.getSatProps(p, SI)
        elif(t is not None):
            self.getSatProps(self.steamTable.psat_t(t),SI)

    def getSatProps(self, p, SI=True):
        '''
        Retrieve the saturated liquid and saturated vapor properties at a specified pressure.
        :param p:
        :param SI:
        :return:
        '''
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)
        self.pSat = p
        self.tSat = self.steamTable.tsat_p(p)
        self.vf = self.steamTable.vL_p(p)
        self.vg = self.steamTable.vV_p(p)
        self.hf = self.steamTable.hL_p(p)
        self.hg = self.steamTable.hV_p(p)
        self.uf = self.steamTable.uL_p(p)
        self.ug = self.steamTable.uV_p(p)
        self.sf = self.steamTable.sL_p(p)
        self.sg = self.steamTable.sV_p(p)
        self.vgf = self.vg - self.vf
        self.hgf = self.hg - self.hf
        self.sgf = self.sg - self.sf
        self.ugf = self.ug - self.uf

class thermoState:
    def __init__(self, p=None,t=None,v=None,u=None,h=None,s=None,x=None):
        """
        This is a class I use for storing a thermodynamic state.  Calling setState requires you to specify two
        independent thermodynamic properties.  One ambiguity exists if you specify both psat and tsat.  In that
        case I assume two-phase with x=0.5
        :param p:
        :param t:
        :param v:
        :param u:
        :param h:
        :param s:
        :param x:
        """
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS)
        self.region = "saturated"
        self.p=p
        self.t=t
        self.v=v
        self.u=u
        self.h=h
        self.s=s
        self.x=x

    def clamp(self, x, low, high):
        if x < low:
            return low
        if x > high:
            return high
        return x

    def between(self, x, low, high):
        return low <= x <= high

    def computeProperties(self):
        """
        Assumes p and t are already calculated
        :return:
        """
        if self.region ==  "two-phase":
            self.u = self.steamTable.uL_p(self.p)+self.x*(self.steamTable.uV_p(self.p)-self.steamTable.uL_p(self.p))
            self.h = self.steamTable.hL_p(self.p) + self.x * (self.steamTable.hV_p(self.p) - self.steamTable.hL_p(self.p))
            self.s = self.steamTable.sL_p(self.p) + self.x * (self.steamTable.sV_p(self.p) - self.steamTable.sL_p(self.p))
            self.v = self.steamTable.vL_p(self.p) + self.x * (self.steamTable.vV_p(self.p) - self.steamTable.vL_p(self.p))
        else:
            self.u = self.steamTable.u_pt(self.p, self.t)
            self.h = self.steamTable.h_pt(self.p, self.t)
            self.s = self.steamTable.s_pt(self.p, self.t)
            self.v = self.steamTable.v_pt(self.p, self.t)
            self.x = 1.0 if self.region == "super-heated vapor" else 0.0

    def setState(self, stProp1, stProp2, stPropVal1, stPropVal2, SI=True):
        """
        Calculates the thermodynamic state variables based on specified values.
        I have thermodynamic variables:  P, T, v, h, u, s and x (7 things) from which I am choosing two.
        Possible number of permutations:  7!/5! =42.
        But, order of the two things does not matter, so 42/2=21
        PT, Pv, Ph, Pu, Ps, Px (6)
        Tv, Th, Tu, Ts, Tx (5)
        vh, vu, vs, vx (4)
        hu, hs, hx (3)
        us, ux (2)
        sx (1)
        Total of 21 cases to deal with.  I will attack them in the order shown above
        :return: nothing
        """
        self.steamTable = XSteam(XSteam.UNIT_SYSTEM_MKS if SI else XSteam.UNIT_SYSTEM_FLS)
        self.region = "saturated"
        self.p = None
        self.t = None
        self.v = None
        self.u = None
        self.h = None
        self.s = None
        self.x = None

        SP = [stProp1, stProp2]
        SP[0] = SP[0].lower()
        SP[1] = SP[1].lower()
        f1 = float(stPropVal1)
        f2 = float(stPropVal2)

        if SP[0] == SP[1]:
            raise ValueError("Specify two different properties.")

        if SP[0] == 'p' or SP[1] == 'p':
            oFlipped = SP[0] != 'p'
            SP1 = SP[0] if oFlipped else SP[1]
            self.p = f1 if not oFlipped else f2
            sat = thermoSatProps(p=self.p, SI=SI)
            tSat = sat.tSat
            if SP1 == 't':
                self.t = f2 if not oFlipped else f1
                if abs(self.t - tSat) < 1e-3:
                    self.region = "two-phase"
                    self.x = 0.5
                    self.t = tSat
                elif self.t < tSat:
                    self.region = "sub-cooled liquid"
                else:
                    self.region = "super-heated vapor"
            elif SP1 == 'v':
                self.v = f2 if not oFlipped else f1
                vf = sat.vf
                vg = sat.vg
                if vf <= self.v <= vg:
                    self.region = "two-phase"
                    self.x = (self.v - vf) / sat.vgf
                    self.t = tSat
                else:
                    self.region = "sub-cooled liquid" if self.v < vf else "super-heated vapor"
                    dt = -5.0 if self.v < vf else 5.0
                    fn1 = lambda T: self.v - self.steamTable.v_pt(self.p, float(T))
                    self.t = float(fsolve(fn1, [tSat + dt])[0])
            elif SP1 == 'u':
                self.u = f2 if not oFlipped else f1
                uf = sat.uf
                ug = sat.ug
                ugf = ug - uf
                if uf <= self.u <= ug:
                    self.region = "two-phase"
                    self.x = (self.u - uf) / ugf
                    self.t = tSat
                else:
                    self.region = "sub-cooled liquid" if self.u < uf else "super-heated vapor"
                    dt = -5.0 if self.u < uf else 5.0
                    fn3 = lambda T: self.u - self.steamTable.u_pt(self.p, float(T))
                    self.t = float(fsolve(fn3, [tSat + dt])[0])
            elif SP1 == 'h':
                self.h = f2 if not oFlipped else f1
                hf = sat.hf
                hg = sat.hg
                hgf = hg - hf
                if hf <= self.h <= hg:
                    self.region = "two-phase"
                    self.x = (self.h - hf) / hgf
                    self.t = tSat
                else:
                    self.region = "sub-cooled liquid" if self.h < hf else "super-heated vapor"
                    self.t = self.steamTable.t_ph(self.p, self.h)
            elif SP1 == 's':
                self.s = f2 if not oFlipped else f1
                sf = sat.sf
                sg = sat.sg
                sgf = sg - sf
                if sf <= self.s <= sg:
                    self.region = "two-phase"
                    self.x = (self.s - sf) / sgf
                    self.t = tSat
                else:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                    self.t = self.steamTable.t_ps(self.p, self.s)
            elif SP1 == 'x':
                self.region = "two-phase"
                self.x = self.clamp(f2 if not oFlipped else f1, 0.0, 1.0)
                self.t = tSat

        elif SP[0] == 't' or SP[1] == 't':
            oFlipped = SP[0] != 't'
            SP1 = SP[0] if oFlipped else SP[1]
            self.t = f1 if not oFlipped else f2
            pSat = self.steamTable.psat_t(self.t)
            sat = thermoSatProps(p=pSat, SI=SI)
            if SP1 == 'v':
                self.v = f2 if not oFlipped else f1
                vf = sat.vf
                vg = sat.vg
                if vf <= self.v <= vg:
                    self.region = "two-phase"
                    self.x = (self.v - vf) / sat.vgf
                    self.p = pSat
                else:
                    self.region = "sub-cooled liquid" if self.v < vf else "super-heated vapor"
                    dp = 0.2 if self.v < vf else -0.2
                    fn7 = lambda P: self.v - self.steamTable.v_pt(float(P), self.t)
                    self.p = float(fsolve(fn7, [pSat + dp])[0])
            elif SP1 == 'u':
                self.u = f2 if not oFlipped else f1
                uf = sat.uf
                ug = sat.ug
                ugf = ug - uf
                if uf <= self.u <= ug:
                    self.region = "two-phase"
                    self.p = pSat
                    self.x = (self.u - uf) / ugf
                else:
                    self.region = "sub-cooled liquid" if self.u < uf else "super-heated vapor"
                    dp = 0.2 if self.u < uf else -0.2
                    fn8 = lambda P: self.u - self.steamTable.u_pt(float(P), self.t)
                    self.p = float(fsolve(fn8, [pSat + dp])[0])
            elif SP1 == 'h':
                self.h = f2 if not oFlipped else f1
                hf = sat.hf
                hg = sat.hg
                hgf = hg - hf
                if hf <= self.h <= hg:
                    self.region = "two-phase"
                    self.p = pSat
                    self.x = (self.h - hf) / hgf
                else:
                    self.region = "sub-cooled liquid" if self.h < hf else "super-heated vapor"
                    self.p = self.steamTable.p_th(self.t, self.h)
            elif SP1 == 's':
                self.s = f2 if not oFlipped else f1
                sf = sat.sf
                sg = sat.sg
                sgf = sg - sf
                if sf <= self.s <= sg:
                    self.region = "two-phase"
                    self.p = pSat
                    self.x = (self.s - sf) / sgf
                else:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                    self.p = self.steamTable.p_ts(self.t, self.s)
            elif SP1 == 'x':
                self.x = self.clamp(f2 if not oFlipped else f1, 0.0, 1.0)
                self.region = "two-phase"
                self.p = pSat

        elif SP[0] == 'v' or SP[1] == 'v':
            oFlipped = SP[0] != 'v'
            SP1 = SP[0] if oFlipped else SP[1]
            self.v = f1 if not oFlipped else f2
            if SP1 == 'h':
                self.h = f2 if not oFlipped else f1
                def fn12(P):
                    sat = thermoSatProps(p=float(P), SI=SI)
                    hf = sat.hf
                    hg = sat.hg
                    vf = sat.vf
                    vg = sat.vg
                    if self.between(self.h, hf, hg):
                        x = (self.h - hf) / sat.hgf
                        return self.v - (vf + x * sat.vgf)
                    return self.v - self.steamTable.v_ph(float(P), self.h)
                self.p = float(fsolve(fn12, [1.0])[0])
                sat = thermoSatProps(p=self.p, SI=SI)
                if sat.vf <= self.v <= sat.vg and sat.hf <= self.h <= sat.hg:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.v - sat.vf) / sat.vgf
                else:
                    self.region = "sub-cooled liquid" if self.v < sat.vf else "super-heated vapor"
                    dt = -5.0 if self.v < sat.vf else 5.0
                    findtgivenv = lambda t: self.v - self.steamTable.v_pt(self.p, float(t))
                    self.t = float(fsolve(findtgivenv, [sat.tSat + dt])[0])
            elif SP1 == 'u':
                self.u = f2 if not oFlipped else f1
                def fn13(PT):
                    p, t = PT
                    sat = thermoSatProps(p=float(p), SI=SI)
                    uf = sat.uf
                    ug = sat.ug
                    vf = sat.vf
                    vg = sat.vg
                    if self.between(self.u, uf, ug):
                        self.x = (self.u - uf) / sat.ugf
                        return [self.v - (vf + self.x * sat.vgf), t - sat.tSat]
                    return [self.v - self.steamTable.v_pt(float(p), float(t)), self.u - self.steamTable.u_pt(float(p), float(t))]
                props = fsolve(fn13, [1, 100])
                self.p = props[0]
                self.t = props[1]
                sat = thermoSatProps(p=self.p, SI=SI)
                uf=sat.uf
                ug=sat.ug
                ugf=ug-uf
                if self.u<uf or self.u>ug:
                    self.region = "sub-cooled liquid" if self.u<uf else "super-heated vapor"
                else:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.u-uf)/ugf
            elif SP1 == 's':
                self.s = f2 if not oFlipped else f1
                def fn14(PT):
                    p, t = PT
                    sat = thermoSatProps(p=float(p), SI=SI)
                    sf = sat.sf
                    sg = sat.sg
                    sgf = sg - sf
                    vf = sat.vf
                    vg = sat.vg
                    vgf = vg - vf
                    if self.between(self.s, sf, sg):
                        self.x = (self.s - sf) / sgf
                        return [self.v - vf - self.x * vgf, t - sat.tSat]
                    return [self.v - self.steamTable.v_pt(float(p),float(t)), self.s - self.steamTable.s_pt(float(p),float(t))]
                props = fsolve(fn14, [1, 100])
                self.p = props[0]
                self.t = props[1]
                sat = thermoSatProps(p=self.p, SI=SI)
                sg=sat.sg
                sf=sat.sf
                sgf=sg-sf
                if self.s < sf or self.s > sg:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                else:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.s - sf) / (sgf)
            elif SP1 == 'x':
                self.x = f2 if not oFlipped else f1
                self.x = self.clamp(self.x, 0.0, 1.0)
                self.region = "two-phase"
                def fn15(p):
                    sat = thermoSatProps(p=float(p), SI=SI)
                    return self.v - (sat.vf + self.x * sat.vgf)
                props = fsolve(fn15, [1])
                self.p = props[0]
                self.t = self.steamTable.tsat_p(self.p)

        elif SP[0] == 'h' or SP[1] == 'h':
            oFlipped = SP[0] != 'h'
            SP1 = SP[0] if oFlipped else SP[1]
            self.h=f1 if not oFlipped else f2
            if SP1 == 'u':
                self.u = f2 if not oFlipped else f1
                def fn16(PT):
                    p,t=PT
                    sat = thermoSatProps(p=float(p), SI=SI)
                    uf=sat.uf
                    ug=sat.ug
                    ugf=ug-uf
                    hf=sat.hf
                    hg=sat.hg
                    hgf=hg-hf
                    if self.between(self.u, uf, ug) and self.between(self.h, hf, hg):
                        self.x = (self.u - uf) / ugf
                        return [self.h - hf - self.x * hgf, t - sat.tSat]
                    return [self.h - self.steamTable.h_pt(float(p),float(t)), self.u - self.steamTable.u_pt(float(p),float(t))]
                props = fsolve(fn16, [1, 100])
                self.p = props[0]
                self.t = props[1]
                sat = thermoSatProps(p=self.p, SI=SI)
                uf = sat.uf
                ug = sat.ug
                ugf = ug - uf
                if self.u < uf or self.u > ug:
                    self.region = "sub-cooled liquid" if self.u < uf else "super-heated vapor"
                else:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.u - uf) / (ugf)
            elif SP1 == 's':
                self.s = f2 if not oFlipped else f1
                def fn17(PT):
                    p,t=PT
                    sat = thermoSatProps(p=float(p), SI=SI)
                    sf=sat.sf
                    sg=sat.sg
                    sgf=sg-sf
                    hf=sat.hf
                    hg=sat.hg
                    hgf=hg-hf
                    if self.between(self.s, sf, sg) and self.between(self.h, hf, hg):
                        self.x = (self.s - sf) / sgf
                        return [self.h - hf - self.x * hgf, t - sat.tSat]
                    return [self.h - self.steamTable.h_pt(float(p),float(t)), self.s - self.steamTable.s_pt(float(p),float(t))]
                props = fsolve(fn17, [1, 100])
                self.p = props[0]
                self.t = props[1]
                sat = thermoSatProps(p=self.p, SI=SI)
                sf = sat.sf
                sg = sat.sg
                sgf = sg - sf
                if self.s < sf or self.s > sg:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                else:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.s - sf) / (sgf)
            elif SP1 == 'x':
                self.x = f2 if not oFlipped else f1
                self.x = self.clamp(self.x, 0.0, 1.0)
                self.region = "two-phase"
                def fn18(p):
                    sat = thermoSatProps(p=float(p), SI=SI)
                    return self.h - (sat.hf + self.x * sat.hgf)
                props = fsolve(fn18, [1])
                self.p = props[0]
                self.t = self.steamTable.tsat_p(self.p)

        elif SP[0] == 'u' or SP[1] == 'u':
            oFlipped = SP[0] != 'u'
            SP1 = SP[0] if oFlipped else SP[1]
            self.u = f1 if not oFlipped else f2
            if SP1 == 's':
                self.s = f2 if not oFlipped else f1
                def fn19(PT):
                    p,t=PT
                    sat = thermoSatProps(p=float(p), SI=SI)
                    sf=sat.sf
                    sg=sat.sg
                    uf=sat.uf
                    ug=sat.ug
                    if self.between(self.s, sf, sg) and self.between(self.u, uf, ug):
                        self.x = (self.s - sf) / sat.sgf
                        return [self.u - (uf + self.x * sat.ugf), t - sat.tSat]
                    return [self.u - self.steamTable.u_pt(float(p),float(t)), self.s - self.steamTable.s_pt(float(p),float(t))]
                props = fsolve(fn19, [1, 100])
                self.p = props[0]
                self.t = props[1]
                sat = thermoSatProps(p=self.p, SI=SI)
                sf = sat.sf
                sg = sat.sg
                sgf = sg - sf
                if self.s < sf or self.s > sg:
                    self.region = "sub-cooled liquid" if self.s < sf else "super-heated vapor"
                else:
                    self.region = "two-phase"
                    self.t = sat.tSat
                    self.x = (self.s - sf) / sgf
            elif SP1 == 'x':
                self.x = f2 if not oFlipped else f1
                self.x=self.clamp(self.x,0,1)
                self.region = "two-phase"
                def fn20(p):
                    sat = thermoSatProps(p=float(p), SI=SI)
                    return self.u - (sat.uf + self.x * sat.ugf)
                props = fsolve(fn20, [1])
                self.p = props[0]
                self.t = self.steamTable.tsat_p(self.p)

        elif SP[0] == 's' or SP[1] == 's':
            oFlipped = SP[0] != 's'
            SP1 = SP[0] if oFlipped else SP[1]
            self.s = f1 if not oFlipped else f2
            if SP1 == 'x':
                self.x = f2 if not oFlipped else f1
                self.x=self.clamp(self.x,0,1)
                self.region = "two-phase"
                def fn21(p):
                    sat = thermoSatProps(p=float(p), SI=SI)
                    return self.s - (sat.sf + self.x * sat.sgf)
                props = fsolve(fn21, [1])
                self.p = props[0]
                self.t = self.steamTable.tsat_p(self.p)

        self.computeProperties()

    def __sub__(self, other):
        delta = thermoState()
        delta.p=self.p-other.p
        delta.t=self.t-other.t
        delta.h=self.h-other.h
        delta.u=self.u-other.u
        delta.s=self.s-other.s
        delta.v=self.v-other.v
        delta.x=self.x-other.x
        return delta

class main_window(QWidget,Ui__frm_StateCalculator):
    def __init__(self):
        super().__init__()
        self.setupUi(self)
        self.SetupSlotsAndSignals()
        self.steamTable=XSteam(XSteam.UNIT_SYSTEM_MKS)
        self.currentUnits='SI'
        self.setUnits()
        self.show()

    def SetupSlotsAndSignals(self):
        """
        I've modified the original to include a state2.  Here I assign slots to GUI actions.
        :return:
        """
        self._rdo_English.clicked.connect(self.setUnits)
        self._rdo_SI.clicked.connect(self.setUnits)

        self._cmb_State1_Property1.currentIndexChanged.connect(self.setUnits)
        self._cmb_State1_Property2.currentIndexChanged.connect(self.setUnits)
        self._cmb_State2_Property1.currentIndexChanged.connect(self.setUnits)
        self._cmb_State2_Property2.currentIndexChanged.connect(self.setUnits)

        self._pb_Calculate.clicked.connect(self.calculateProperties)

    def convertValue(self, value, propText, toSI):
        if 'Pressure' in propText:
            return value * UC.psi_to_bar if toSI else value * UC.bar_to_psi
        elif 'Temperature' in propText:
            return UC.F_to_C(value) if toSI else UC.C_to_F(value)
        elif 'Energy' in propText:
            return value * UC.btuperlb_to_kJperkg if toSI else value * UC.kJperkg_to_btuperlb
        elif 'Enthalpy' in propText:
            return value * UC.btuperlb_to_kJperkg if toSI else value * UC.kJperkg_to_btuperlb
        elif 'Entropy' in propText:
            return value * UC.btuperlbF_to_kJperkgC if toSI else value * UC.kJperkgC_to_btuperlbF
        elif 'Volume' in propText:
            return value * UC.ft3perlb_to_m3perkg if toSI else value * UC.m3perkg_to_ft3perlb
        return value

    def unitText(self, propText):
        if 'Pressure' in propText:
            return self.p_Units
        elif 'Temperature' in propText:
            return self.t_Units
        elif 'Energy' in propText:
            return self.u_Units
        elif 'Enthalpy' in propText:
            return self.h_Units
        elif 'Entropy' in propText:
            return self.s_Units
        elif 'Volume' in propText:
            return self.v_Units
        elif 'Quality' in propText:
            return ""
        return ""

    def safeFloat(self, lineEdit, default=0.0):
        try:
            return float(lineEdit.text())
        except:
            return default

    def updateSpecifiedProperty(self, combo, lineEdit, label, UnitChange, toSI):
        prop = combo.currentText()
        value = self.safeFloat(lineEdit)
        label.setText(self.unitText(prop))
        if UnitChange:
            value = self.convertValue(value, prop, toSI)
            lineEdit.setText("{:0.3f}".format(value))

    def setUnits(self):
        """
        This sets the units for the selected specified properties.
        Units for the thermodynamic properties are set upon pushing calculate button.
        :return:
        """
        SI=self._rdo_SI.isChecked()
        newUnits='SI' if SI else 'EN'
        UnitChange = self.currentUnits != newUnits
        self.currentUnits = newUnits

        if SI:
            self.steamTable=XSteam(XSteam.UNIT_SYSTEM_MKS)
            self.l_Units = "m"
            self.p_Units = "bar"
            self.t_Units = "C"
            self.m_Units = "kg"
            self.time_Units = "s"
            self.energy_Units = "W"
            self.u_Units = "kJ/kg"
            self.h_Units = "kJ/kg"
            self.s_Units = "kJ/kg*C"
            self.v_Units = "m^3/kg"
        else:
            self.steamTable=XSteam(XSteam.UNIT_SYSTEM_FLS)
            self.l_Units = "ft"
            self.p_Units = "psi"
            self.t_Units = "F"
            self.m_Units = "lb"
            self.time_Units = "s"
            self.energy_Units = "btu"
            self.u_Units = "btu/lb"
            self.h_Units = "btu/lb"
            self.s_Units = "btu/lb*F"
            self.v_Units = "ft^3/lb"

        self.updateSpecifiedProperty(self._cmb_State1_Property1, self._le_State1_Property1, self._lbl_State1_Property1_Units, UnitChange, SI)
        self.updateSpecifiedProperty(self._cmb_State1_Property2, self._le_State1_Property2, self._lbl_State1_Property2_Units, UnitChange, SI)
        self.updateSpecifiedProperty(self._cmb_State2_Property1, self._le_State2_Property1, self._lbl_State2_Property1_Units, UnitChange, SI)
        self.updateSpecifiedProperty(self._cmb_State2_Property2, self._le_State2_Property2, self._lbl_State2_Property2_Units, UnitChange, SI)

    def clamp(self, x, low, high):
        """
        This clamps a float x between a high and low limit inclusive
        :param x:
        :param low:
        :param high:
        :return:
        """
        if x<low:
            return low
        if x>high:
            return high
        return x

    def between(self, x, low, high):
        """
        Tells if x is between low and high inclusive
        :param x:
        :param low:
        :param high:
        :return:
        """
        if x>=low and x<=high:
            return True
        return False

    def getSatProps_p(self, p):
        """
        Given a pressure, calculate the saturated properties for that isobar
        :param p:
        :return: a thermoSatProps object containing all the saturated properties for that isobar
        """
        return thermoSatProps(p=p, SI=self._rdo_SI.isChecked())

    def getSatProps_t(self, t):
        """
        Given a temperature, calculate the saturation pressure and then
        calculate all other saturated properties
        :param t:
        :return: a thermoSatProps object containing all the saturation properties at this temperature
        """
        return thermoSatProps(t=t, SI=self._rdo_SI.isChecked())

    def makeLabel(self, state):
        """
        Given that I have T&P, find the other properties and make the label
        :return:
        """
        stProps = "Region = {:}".format(state.region)
        stProps += "\nPressure = {:0.3f} ({:})".format(state.p, self.p_Units)
        stProps += "\nTemperature = {:0.3f} ({:})".format(state.t, self.t_Units)
        stProps += "\nInternal Energy = {:0.3f} ({:})".format(state.u, self.u_Units)
        stProps += "\nEnthalpy = {:0.3f} ({:})".format(state.h, self.h_Units)
        stProps += "\nEntropy = {:0.3f} ({:})".format(state.s, self.s_Units)
        stProps += "\nSpecific Volume = {:0.3f} ({:})".format(state.v, self.v_Units)
        stProps += "\nQuality = {:0.3f}".format(state.x)
        return stProps

    def makeDeltaLabel(self, state1,state2):
        """
        calculatet the change in thermodynamic properties and put them in the form of a label
        :param state1:
        :param state2:
        :return:
        """
        stDelta="Property change:"
        stDelta+="\nT2-T1 = {:0.3f} {:}".format(state2.t - state1.t, self.t_Units)
        stDelta+="\nP2-P1 = {:0.3f} {:}".format(state2.p-state1.p, self.p_Units)
        stDelta+="\nh2-h1 = {:0.3f} {:}".format(state2.h-state1.h, self.h_Units)
        stDelta+="\nu2-u1 = {:0.3f} {:}".format(state2.u-state1.u, self.u_Units)
        stDelta+="\ns2-s1 = {:0.3f} {:}".format(state2.s-state1.s, self.s_Units)
        stDelta+="\nv2-v1 = {:0.3f} {:}".format(state2.v-state1.v, self.v_Units)
        stDelta+="\nx2-x1 = {:0.3f}".format(state2.x-state1.x)
        return stDelta

    def propertySymbol(self, propText):
        if '(p)' in propText:
            return 'p'
        if '(T)' in propText:
            return 't'
        if '(x)' in propText:
            return 'x'
        if '(u)' in propText:
            return 'u'
        if '(h)' in propText:
            return 'h'
        if '(v)' in propText:
            return 'v'
        if '(s)' in propText:
            return 's'
        return ''

    def calculateProperties(self):
        try:
            SI = self._rdo_SI.isChecked()

            st1Prop1 = self.propertySymbol(self._cmb_State1_Property1.currentText())
            st1Prop2 = self.propertySymbol(self._cmb_State1_Property2.currentText())
            st1Val1 = float(self._le_State1_Property1.text())
            st1Val2 = float(self._le_State1_Property2.text())

            st2Prop1 = self.propertySymbol(self._cmb_State2_Property1.currentText())
            st2Prop2 = self.propertySymbol(self._cmb_State2_Property2.currentText())
            st2Val1 = float(self._le_State2_Property1.text())
            st2Val2 = float(self._le_State2_Property2.text())

            state1 = thermoState()
            state1.setState(st1Prop1, st1Prop2, st1Val1, st1Val2, SI)

            state2 = thermoState()
            state2.setState(st2Prop1, st2Prop2, st2Val1, st2Val2, SI)

            self._lbl_State1Properties.setText(self.makeLabel(state1))
            self._lbl_State2Properties.setText(self.makeLabel(state2))
            self._lbl_StateChangeProperties.setText(self.makeDeltaLabel(state1, state2))
            self._lbl_Warning.setText("")
        except Exception as e:
            self._lbl_Warning.setText(str(e))

#endregion

#region function definitions
def main():
    app = QApplication(sys.argv)
    mw = main_window()
    sys.exit(app.exec_())
#endregion

#region function calls
if __name__ == '__main__':
    main()
#endregion