// Independent CRM research: default, unmodified FILE_AIRFOIL, OpenVSP 3.50.5.
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include "eli/geom/curve/piecewise.hpp"
#include "eli/geom/curve/bezier.hpp"
#include "eli/geom/curve/piecewise_cubic_spline_creator.hpp"
#include "eli/geom/curve/piecewise_binary_cubic_creator.hpp"
#include "eli/geom/intersect/minimum_dimension_curve.hpp"
using namespace eli::geom::curve;
using C=piecewise<bezier,double,3>; using P=C::point_type; using Tol=C::tolerance_type;
using Spline=piecewise_cubic_spline_creator<double,3,Tol>;
using Binary=piecewise_binary_cubic_creator<double,3,Tol>;
C line(P a,P b,double t,double dt){C r; C::curve_type s;s.resize(1);s.set_control_point(a,0);s.set_control_point(b,1);r.set_t0(t);r.push_back(s,dt);return r;}
int main(){
 int nl,nu,nw;double chord;if(!(std::cin>>nl>>nu>>nw>>chord))return 1;
 std::vector<P> p(nl+nu-1);for(int i=0;i<nl;i++){double x,y;std::cin>>x>>y;p[nl-1-i]=P(x,y,0);}for(int i=0;i<nu;i++){double x,y;std::cin>>x>>y;if(i)p[nl-1+i]=P(x,y,0);}
 std::vector<double>a(p.size(),0);for(size_t i=1;i<p.size();i++){double ds=(p[i]-p[i-1]).norm();if(ds<1e-8)ds=1./p.size();a[i]=a[i-1]+ds;}double ll=a[nl-1],lu=a.back()-ll;for(size_t i=0;i<a.size();i++)a[i]=i<(size_t)(nl-1)?a[i]*(2./ll):2+(a[i]-ll)*(2./lu);
 C base;Spline sp(p.size()-1);sp.set_t0(0);for(size_t i=0;i+1<a.size();i++)sp.set_segment_dt(a[i+1]-a[i],i);sp.set_chip(p.begin(),eli::geom::general::NOT_CONNECTED);if(!sp.create(base))return 2;
 // VspCurve::Decompose / Compose. Ratio is 1 for the CRM file-airfoil builder.
 C low,up;Binary bc;base.split(low,up,2);bc.setup(low,1e-6,.01,2,12);bc.create(low);bc.setup(up,1e-6,.01,2,12);bc.create(up);up.reverse();up.set_t0(0);
 std::vector<double> pm,pu;low.get_pmap(pm);up.get_pmap(pu);pm.insert(pm.end(),pu.begin(),pu.end());std::sort(pm.begin(),pm.end());pm.erase(std::unique(pm.begin(),pm.end()),pm.end());for(double u:pm){low.split(u);up.split(u);}
 C cam,thick;cam.scaledsum(.5,low,.5,up);thick.scaledsum(1,up,-1,cam);C sq;sq.square(thick);auto sum=sq.sumcompcurve();sum.scale(-1.);double ut;double toc=2*sqrt(-eli::geom::intersect::minimum_dimension(ut,sum,0));
 base.clear();up.clear();base.scaledsum(1,cam,-1,thick);up.scaledsum(1,cam,1,thick);up.reverse();base.push_back(up);base.set_tmax(4);base.scale(chord);
 // XSecCurve::CloseTE and CloseLE, flat LE/TE, no trim/deflection.
 constexpr double m=.004;P a0=base.f(0),a4=base.f(4),mid=(a0+a4)*.5;base.scale_t(m,4-m);C c=line(mid,a0,0,m);c.push_back(base);c.push_back(line(a4,mid,4-m,m));c.set_tmax(4);
 C tl,tu,lmain,umain;c.split(low,up,2);low.split(tl,lmain,m);up.split(umain,tu,4-m);lmain.scale_t(m,2-m);umain.scale_t(2+m,4-m);P le0=lmain.f(2-m),le1=umain.f(2+m),le=(le0+le1)*.5;
 // VspCurve::ToBinaryCubic, wingtype=true, two side segments.
 double tol=1e-6*chord*std::hypot(1.,toc);bc.setup(lmain,tol,.01,2,12);bc.corner_create(lmain);bc.setup(umain,tol,.01,2,12);bc.corner_create(umain);
 c=tl;c.push_back(lmain);c.push_back(line(le0,le,2-m,m));c.push_back(line(le,le1,2,m));c.push_back(umain);c.push_back(tu);c.set_tmax(4);
 std::cout<<std::setprecision(17)<<toc<<"\n";for(int i=0;i<nw;i++){double w;std::cin>>w;P q=c.f(w);std::cout<<q[0]<<" "<<q[1]<<"\n";}
}
