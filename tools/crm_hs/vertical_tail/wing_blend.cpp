// Independent CRM research: default, unmodified FILE_AIRFOIL, OpenVSP 3.50.5.
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
using std::vector;
#include "eli/geom/surface/piecewise_general_skinning_surface_creator.hpp"
#include "eli/geom/surface/piecewise_multicap_surface_creator.hpp"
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
C read_rib(){
 int nl,nu;double chord,twist,x,y,z;std::cin>>nl>>nu>>chord>>twist>>x>>y>>z;
 std::vector<P> p(nl+nu-1);for(int i=0;i<nl;i++){double x,y;std::cin>>x>>y;p[nl-1-i]=P(x,y,0);}for(int i=0;i<nu;i++){double x,y;std::cin>>x>>y;if(i)p[nl-1+i]=P(x,y,0);}
 std::vector<double>a(p.size(),0);for(size_t i=1;i<p.size();i++){double ds=(p[i]-p[i-1]).norm();if(ds<1e-8)ds=1./p.size();a[i]=a[i-1]+ds;}double ll=a[nl-1],lu=a.back()-ll;for(size_t i=0;i<a.size();i++)a[i]=i<(size_t)(nl-1)?a[i]*(2./ll):2+(a[i]-ll)*(2./lu);
 C base;Spline sp(p.size()-1);sp.set_t0(0);for(size_t i=0;i+1<a.size();i++)sp.set_segment_dt(a[i+1]-a[i],i);sp.set_chip(p.begin(),eli::geom::general::NOT_CONNECTED);if(!sp.create(base))throw std::runtime_error("spline");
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
 C::rotation_matrix_type r; double a0t=twist*std::acos(-1.)/180.; double ct=std::cos(a0t),st=std::sin(a0t); r<<ct,0,st, 0,1,0, -st,0,ct;
 // local airfoil x,y -> global x,z, then rotate around Y.
 C::rotation_matrix_type basis;basis<<1,0,0,0,0,-1,0,1,0;
 c.rotate(r*basis);c.translate(P(x,y,z));return c;
}
int main(int argc,char**argv){
 using S=eli::geom::surface::piecewise<eli::geom::surface::bezier,double,3>;
 using G=eli::geom::surface::piecewise_general_skinning_surface_creator<double,3,S::tolerance_type>;
 using M=eli::geom::surface::piecewise_multicap_surface_creator<double,3,S::tolerance_type>;
 // Restricted prototype: identical normalized foil, zero twist/dihedral; only LE guide blends.
 int nr,nu,nw;double len; if(!(std::cin>>nr>>nu>>nw>>len))return 1;
 C unit=read_rib();
 std::vector<G::rib_data_type> ribs(nr);std::vector<double> p(nr);
 for(int i=0;i<nr;i++){
   double x,y,chord;int c2; std::cin>>p[i]>>x>>y>>chord>>c2;
   C r=unit;r.scale(chord);r.translate(P(x,y,0));ribs[i].set_f(r);
   if(c2)ribs[i].set_continuity(G::rib_data_type::C2);
 }
 G gc;S s;if(!gc.set_conditions(ribs,std::vector<G::index_type>(nr-1,0),false))return 2;
 gc.set_u0(p[0]);for(int i=0;i<nr-1;i++)gc.set_segment_du(p[i+1]-p[i],i);if(!gc.create(s))return 3;
 // Native order: close root first, then the tip. Raw U begins at 0 after root cap.
 M root;S closed;
 if(!root.set_conditions(s,M::FLAT,1.,M::CAP_UMIN,1.,0.,.5,P(0,0,0),false)||!root.create(closed))return 4;
 s=closed; s.set_u0(0.);
 M cap;S out;int mode=argc>3?std::stoi(argv[3]):0;
 double offset=argc>1?std::stod(argv[1]):0.;bool sweep=argc>2?std::stoi(argv[2])!=0:false;
 if(mode<0||mode>4)return 5;
 if(mode){
  C b,e,d,dsq;
  cap.set_ext_conditions(mode==2||mode==4,mode==3||mode==4);
  if(!cap.set_conditions(s,M::FLAT,1.,M::CAP_UMAX,len,0.,1.,P(0,0,0),sweep)||!cap.create_curve(b))return 6;
  if(!cap.set_conditions(s,M::ROUND,1.,M::CAP_UMAX,len,0.,1.,P(0,0,0),sweep)||!cap.create_curve(e))return 7;
  b.scale(-1.);d.sum(b,e);dsq.square(d);auto ss=dsq.sumcompcurve();ss.scale(-1.);
  C::onedpiecewisecurve sw,obj;cap.create_sweepfactor_sq_curve(sw);cap.dirty_prep();obj.product(ss,sw);
  double wlow;double hmax=std::sqrt(-eli::geom::intersect::minimum_dimension(wlow,obj,0));
  s.split_v(s.get_vmax()-wlow);s.split_v(wlow);
  C::onedpiecewisecurve::curve_type c;obj.get(c,1);double hstart=std::sqrt(std::max(0.,-c.get_control_point(0).x()));
  obj.get(c,obj.number_segments()-2);double hend=std::sqrt(std::max(0.,-c.get_control_point(c.degree()).x()));
  cap.set_h_vals(wlow,hmax,hstart,hend);
 }
 if(!cap.set_conditions(s,mode?M::ROUND_EXT:M::ROUND,1.,M::CAP_UMAX,len,offset,1.,P(0,0,0),sweep)||!cap.create(out))return 8;
 std::cerr<<std::setprecision(17)<<"domain "<<out.get_u0()<<" "<<out.get_umax()<<" "<<out.get_v0()<<" "<<out.get_vmax()<<"\n";
 std::vector<double> u(nu),w(nw);for(auto &v:u)std::cin>>v;for(auto &v:w)std::cin>>v;
 std::cout<<std::setprecision(17);for(auto t:u)for(auto v:w){auto q=out.f(t*out.get_umax(),v);std::cout<<q[0]<<" "<<-q[2]<<" "<<q[1]<<"\n";}
}
