// debugstar.js — reads a SaturatedStarRestore debug file and prints radial profiles.
// Usage: node tools/debugstar.js <file.json> [--refit] [param=value ...]
// --refit reruns the restore on the saved crop with the saved (or overridden) parameters.

var fs = require( "fs" );
var path = require( "path" );

var args = process.argv.slice( 2 );
if ( args.length < 1 )
{
   console.log( "Usage: node tools/debugstar.js <file.json> [--refit] [param=value ...]" );
   process.exit( 2 );
}
var doc = JSON.parse( fs.readFileSync( args[0], "utf8" ) );
var refit = args.indexOf( "--refit" ) >= 0;
var overrides = {};
args.slice( 1 ).forEach( function( a )
{
   var m = a.match( /^(\w+)=(.+)$/ );
   if ( m ) overrides[m[1]] = isNaN( Number( m[2] ) ) ? m[2] : Number( m[2] );
} );

// Load the portable math block straight from the script.
var src = fs.readFileSync( path.join( __dirname, "..", "src/scripts/SaturatedStarRestore/SaturatedStarRestore.js" ), "utf8" );
var i0 = src.indexOf( "// BEGIN portable star math" ), i1 = src.indexOf( "// END portable star math" );
var M = new Function( src.substring( i0, i1 ) +
   "\nreturn { defaultParameters: defaultParameters, moffatAlpha: moffatAlpha, restoreImage: restoreImage };" )();

function f( v, n ) { return v === undefined || v === null || isNaN( v ) ? "-" : v.toFixed( n === undefined ? 4 : n ); }
function pad( s, n ) { s = String( s ); while ( s.length < n ) s = " " + s; return s; }

function model( fit, c, x, y )
{
   var a = M.moffatAlpha( fit.fwhm, fit.beta );
   var r2 = ( x - fit.x0 )*( x - fit.x0 ) + ( y - fit.y0 )*( y - fit.y0 );
   return fit.ab[c].A*Math.pow( 1 + r2/( a*a ), -fit.beta ) + fit.ab[c].B;
}

function report( d, scale, title )
{
   var nc = d.orig.length, rw = d.rect.x1 - d.rect.x0 + 1, rh = d.rect.y1 - d.rect.y0 + 1;
   console.log( "\n=== " + title + ": star at (" + f( d.cx, 1 ) + ", " + f( d.cy, 1 ) + ")  " + d.status +
                ( d.reason ? " (" + d.reason + ")" : "" ) );
   console.log( "core radius " + f( d.rCore, 2 ) + " px, window radius " + f( d.R, 1 ) + " px, clipped channels " +
                ( d.clipBits !== undefined ? d.clipBits.toString( 2 ) : "-" ) + ", clip values " +
                ( d.clipVal ? d.clipVal.map( function( v ) { return f( v ); } ).join( " / " ) : "-" ) );
   if ( d.used )
      console.log( "samples per channel " + d.used.map( function( u ) { return u.n + ( u.clipped ? " (wings)" : " (all)" ); } ).join( " / " ) +
                   ( d.weights ? ", weights " + d.weights.map( function( v ) { return v.toExponential( 2 ); } ).join( " / " ) : "" ) );
   [ [ "first fit", d.fitFirst ], [ "final fit", d.fit ] ].forEach( function( t )
   {
      var q = t[1];
      if ( !q ) return;
      console.log( t[0] + ": centre (" + f( q.x0, 2 ) + ", " + f( q.y0, 2 ) + "), FWHM " + f( q.fwhm, 3 ) + ", beta " + f( q.beta, 3 ) +
                   ", A " + q.ab.map( function( v ) { return f( v.A ); } ).join( " / " ) +
                   ", B " + q.ab.map( function( v ) { return f( v.B, 5 ); } ).join( " / " ) );
   } );
   if ( !d.fit )
      return;

   // Radial bins of 1 px around the fitted centre.
   var used = d.used.map( function( u )
   {
      var s = {};
      u.xy.forEach( function( p ) { s[p[0] + "," + p[1]] = 1; } );
      return s;
   } );
   var bins = [];
   for ( var y = 0; y < rh; ++y )
      for ( var x = 0; x < rw; ++x )
      {
         var X = d.rect.x0 + x, Y = d.rect.y0 + y, k = y*rw + x;
         var r = Math.sqrt( ( X - d.fit.x0 )*( X - d.fit.x0 ) + ( Y - d.fit.y0 )*( Y - d.fit.y0 ) );
         var b = Math.floor( r );
         if ( b > d.R ) continue;
         if ( !bins[b] ) bins[b] = { n: 0, region: 0, ch: [] };
         var B = bins[b];
         B.n++;
         if ( d.region[k] == 1 ) B.region++;
         for ( var c = 0; c < nc; ++c )
         {
            if ( !B.ch[c] ) B.ch[c] = { o: 0, m: 0, r: 0, f: 0, res: 0, nu: 0 };
            var C = B.ch[c], mv = model( d.fit, c, X, Y );
            C.o += d.orig[c][k]; C.m += mv;
            if ( d.restored ) C.r += d.restored[c][k];
            if ( d.final ) C.f += d.final[c][k]/scale;
            if ( used[c][X + "," + Y] ) { C.res += d.orig[c][k] - mv; C.nu++; }
         }
      }

   for ( var c = 0; c < nc; ++c )
   {
      console.log( "\nchannel " + c + ( d.used[c].clipped ? " (clipped)" : "" ) +
                   "      r   in-core    original     model    restored  final/scale  fit residual (n)" );
      for ( var b = 0; b < bins.length; ++b )
      {
         var B = bins[b];
         if ( !B ) continue;
         var C = B.ch[c];
         console.log( pad( b, 21 ) + pad( Math.round( 100*B.region/B.n ) + "%", 10 ) +
                      pad( f( C.o/B.n ), 12 ) + pad( f( C.m/B.n ), 10 ) +
                      pad( d.restored ? f( C.r/B.n ) : "-", 12 ) + pad( d.final ? f( C.f/B.n ) : "-", 13 ) +
                      pad( C.nu ? f( C.res/C.nu, 5 ) + " (" + C.nu + ")" : "-", 18 ) );
      }
   }
}

console.log( doc.script + " " + doc.version + ", image " + doc.image + " " + doc.width + "x" + doc.height +
             ", channels " + doc.channels + ", origMax " + f( doc.origMax ) + ", output scale " + f( doc.scale, 6 ) );
console.log( "params " + JSON.stringify( doc.params ) );

doc.stars.forEach( function( d, i )
{
   report( d, doc.scale, "PixInsight run #" + i );
   if ( !refit )
      return;

   // Rerun on the saved crop; detection levels follow the crop, so keep the original max.
   var rw = d.rect.x1 - d.rect.x0 + 1, rh = d.rect.y1 - d.rect.y0 + 1;
   var chans = d.orig.map( function( a ) { return Float32Array.from( a ); } );
   var P = M.defaultParameters();
   Object.keys( doc.params ).forEach( function( k ) { if ( k in P ) P[k] = doc.params[k]; } );
   Object.keys( overrides ).forEach( function( k ) { P[k] = overrides[k]; } );
   var cmax = 0;
   chans.forEach( function( ch ) { ch.forEach( function( v ) { if ( v > cmax ) cmax = v; } ); } );
   if ( cmax > 0 ) P.detectFraction = Math.min( 0.95, P.detectFraction*doc.origMax/cmax );
   P.onlyRect = { x0: d.cx - d.rect.x0 - 1, y0: d.cy - d.rect.y0 - 1, x1: d.cx - d.rect.x0 + 1, y1: d.cy - d.rect.y0 + 1 };
   P.debugOut = [];
   M.restoreImage( chans, rw, rh, P, function() {}, null );
   if ( P.debugOut.length == 0 )
   {
      console.log( "\nrefit: star not found in the crop" );
      return;
   }
   var e = P.debugOut[0];
   // Back to image coordinates so both reports line up.
   e.rect = d.rect;
   e.cx += d.rect.x0; e.cy += d.rect.y0;
   [ e.fit, e.fitFirst ].forEach( function( q ) { if ( q ) { q.x0 += d.rect.x0; q.y0 += d.rect.y0; } } );
   if ( e.used ) e.used.forEach( function( u ) { u.xy = u.xy.map( function( p ) { return [ p[0] + d.rect.x0, p[1] + d.rect.y0 ]; } ); } );
   report( e, 1, "refit" + ( Object.keys( overrides ).length ? " " + JSON.stringify( overrides ) : "" ) );
} );
