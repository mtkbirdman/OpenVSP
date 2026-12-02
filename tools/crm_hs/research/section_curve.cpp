// Independent research harness. Uses the bundled Code-Eli, not OpenVSP runtime.
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include "eli/geom/curve/piecewise.hpp"
#include "eli/geom/curve/bezier.hpp"
#include "eli/geom/curve/piecewise_circle_creator.hpp"
#include "eli/geom/curve/piecewise_cubic_spline_creator.hpp"
#include "eli/geom/curve/piecewise_binary_cubic_creator.hpp"
using namespace eli::geom::curve;
using C = piecewise<bezier,double,3>;
using P = C::point_type;
using Tol = C::tolerance_type;
using Spline = piecewise_cubic_spline_creator<double,3,Tol>;
int main(){
 int type,n,nw; double width,height;
 if(!(std::cin>>type>>width>>height>>n>>nw)) return 1;
 C base;
 if(type==0){C::curve_type seg; seg.resize(1);seg.set_control_point(P::Zero(),0);seg.set_control_point(P::Zero(),1);base.set_t0(0);for(int j=0;j<4;j++)base.push_back(seg,1);}
 else if(type==1){piecewise_ellipse_creator<double,3,Tol> pec(4);pec.set_origin(P::Zero());pec.set_x_axis_radius(width/2);pec.set_y_axis_radius(height/2);pec.set_t0(0);for(int j=0;j<4;j++)pec.set_segment_dt(1,j);if(!pec.create(base))return 2;base.reverse();}
 else if(type==2){std::vector<P> pts(n);std::vector<double> arc(n+1,0);int ib=0,it=0;for(int j=0;j<n;j++){double y,z;std::cin>>y>>z;pts[j]=P(y,z,0);if(z<0&&fabs(y)<fabs(pts[ib][0]))ib=j;if(z>0&&fabs(y)<fabs(pts[it][0]))it=j;}int il=2*ib;if(!(0<ib&&ib<il&&il<it&&it<n))return 3;for(int j=1;j<=n;j++){double ds=(pts[j%n]-pts[j-1]).norm();if(ds<1e-8)ds=1.0/n;arc[j]=arc[j-1]+ds;}int ix[]={0,ib,il,it,n};double a[5];for(int j=0;j<5;j++)a[j]=arc[ix[j]];
 // Parameterize each quadrant by its own arc length, as FileXSec does.
 std::vector<double> raw=arc;for(int q=0;q<4;q++)for(int j=ix[q];j<=ix[q+1];j++)arc[j]=q+(raw[j]-a[q])/(a[q+1]-a[q]);
 Spline s(n);s.set_t0(0);for(int j=0;j<n;j++)s.set_segment_dt(arc[j+1]-arc[j],j);s.set_chip(pts.begin(),eli::geom::general::C1);if(!s.create(base))return 4;}
 else if(type==3){base.set_t0(0);for(int q=0;q<4;q++){C::curve_type seg;seg.resize(3);for(int j=0;j<4;j++){double y,z;std::cin>>y>>z;seg.set_control_point(P(y,z,0),j);}base.push_back(seg,1);}}
 else return 5;
 if(type){C low,up,tmp; base.split(low,up,2);piecewise_binary_cubic_creator<double,3,Tol> bc;double tol=1e-6*std::hypot(width,height);bc.setup(low,tol,.01,2,12);bc.corner_create(tmp);bc.setup(up,tol,.01,2,12);bc.corner_create(base);tmp.push_back(base);tmp.set_tmax(4);base=tmp;}
 std::vector<double> pm;base.get_pmap(pm);std::cout<<std::setprecision(17)<<pm.size()<<"\n";for(double v:pm)std::cout<<v<<" ";std::cout<<"\n";
 for(int j=0;j<nw;j++){double t;std::cin>>t;P v=base.f(t);std::cout<<v[0]<<" "<<v[1]<<"\n";}
}
