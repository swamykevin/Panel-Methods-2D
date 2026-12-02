function result = postprocessPanelSolution( ...
    geom,aoaDeg,Uinf,Cp,tangentialVelocity,circulation)
%POSTPROCESSPANELSOLUTION Compute pressure forces, moment and K-J lift.

    aoaDeg = aoaDeg(:)';
    alpha = deg2rad(aoaDeg);

    dCx = bsxfun(@times,Cp,-geom.nx.*geom.S/geom.chord);
    dCy = bsxfun(@times,Cp,-geom.ny.*geom.S/geom.chord);

    Cx = sum(dCx,1);
    Cy = sum(dCy,1);

    CL = Cy.*cos(alpha)-Cx.*sin(alpha);
    CD = Cy.*sin(alpha)+Cx.*cos(alpha);

    xArm = (geom.XC-geom.xQuarterChord)/geom.chord;
    yArm = geom.YC/geom.chord;
    CM = sum(bsxfun(@times,dCy,xArm)- ...
             bsxfun(@times,dCx,yArm),1);

    result.aoaDeg = aoaDeg;
    result.Cp = Cp;
    result.Vt = tangentialVelocity;
    result.Cx = Cx;
    result.Cy = Cy;
    result.CL = CL;
    result.CD = CD;
    result.CM = CM;
    result.circulation = circulation;
    result.CL_KJ = 2*circulation/(Uinf*geom.chord);
end

