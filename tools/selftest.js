// selftest.js — syntax checks and tests of the portable star math of SaturatedStarRestore.js.
// Runs under Node.js or macOS jsc; throws on failure so both runtimes exit non-zero.

var SCRIPT = "src/scripts/SaturatedStarRestore/SaturatedStarRestore.js";

function readText( path )
{
   if ( typeof require === "function" )
      return require( "fs" ).readFileSync( path, "utf8" );
   return read( path );
}

function log( s )
{
   if ( typeof console !== "undefined" && console.log )
      console.log( s );
   else
      print( s );
}

var failures = 0, passed = 0;
function check( cond, what )
{
   if ( cond )
      ++passed;
   else
   {
      ++failures;
      log( "FAIL: " + what );
   }
}
function relErr( a, b ) { return Math.abs( a - b )/Math.abs( b ); }

var src = readText( SCRIPT );
var lines = src.split( "\n" );

// ---- Directive and preprocessor checks ----
check( lines[0] === "#engine v8", "first line is exactly '#engine v8' (CRLF checkout?)" );
check( src.indexOf( "\\//" ) < 0, "no '\\//' anywhere (PixInsight preprocessor strips '//' even in regex literals)" );
var info = lines.filter( function( l ) { return l.indexOf( "#feature-info" ) === 0; } );
check( info.length === 1 && !/\\\s*$/.test( info[0] ), "#feature-info is one line without continuation" );
check( /^#feature-id\s+\w+ : \w+ > \w+/.test( lines[1] ), "#feature-id is 'Id : Category > Label'" );
check( !/#include\s+<pjsr\/(Sizer|NumericControl)\.jsh>/.test( src ),
       "no Sizer.jsh / NumericControl.jsh include (native under V8: 'already declared')" );
check( src.indexOf( "__base__" ) < 0, "no __base__ dialog idiom (throws under V8)" );
check( src.indexOf( "CoreApplication.ensureMinimumVersion( 1, 9, 4 )" ) > 0, "minimum version check" );

// ---- Whole-file parse check (directives removed, nothing executed) ----
// #__FILE__ is a preprocessor macro: PixInsight replaces it with the script path string.
var body = lines.map( function( l ) { return l.charAt( 0 ) === "#" ? "" : l; } ).join( "\n" )
                .split( "#__FILE__" ).join( "\"/x/SaturatedStarRestore.js\"" );
try
{
   new Function( body );
   check( true, "parse" );
}
catch ( e )
{
   check( false, "script parses: " + e.message );
}

// ---- Portable math block ----
var BEGIN = "// BEGIN portable star math", END = "// END portable star math";
var i0 = src.indexOf( BEGIN ), i1 = src.indexOf( END );
check( i0 > 0 && i1 > i0, "math block markers present" );
var M = new Function( src.substring( i0, i1 ) +
   "\nreturn { defaultParameters: defaultParameters, moffatAlpha: moffatAlpha, nelderMead: nelderMead," +
   " fitMoffat: fitMoffat, moffatValue: moffatValue, median: median, starPos: starPos," +
   " markClippedCores: markClippedCores, labelStars: labelStars," +
   " restoreImage: restoreImage, finishChannels: finishChannels, cropChannels: cropChannels," +
   " crossSection: crossSection, niceStep: niceStep };" )();

var quiet = function() {};

// moffatAlpha: profile is half maximum at r = FWHM/2.
[ [ 3, 2.5 ], [ 5, 1.5 ], [ 2, 8 ] ].forEach( function( t )
{
   var a = M.moffatAlpha( t[0], t[1] );
   var v = Math.pow( 1 + Math.pow( t[0]/2/a, 2 ), -t[1] );
   check( Math.abs( v - 0.5 ) < 1e-12, "moffatAlpha gives half maximum at FWHM/2 for " + t );
} );

// median and Nelder-Mead basics.
check( M.median( [ 3, 1, 2 ] ) === 2 && M.median( [ 4, 1, 3, 2 ] ) === 2.5, "median odd/even" );
var nm = M.nelderMead( function( p ) { return ( p[0] - 1 )*( p[0] - 1 ) + 10*( p[1] + 2 )*( p[1] + 2 ); },
                       [ 0, 0 ], [ 1, 1 ], 500, 1e-14 );
check( Math.abs( nm.x[0] - 1 ) < 1e-3 && Math.abs( nm.x[1] + 2 ) < 1e-3, "Nelder-Mead finds a quadratic minimum" );

// ---- Synthetic field: Moffat stars, each clipped at its own level, plus noise ----
function rng( seed )
{
   var s = seed;
   return function() { s = ( s*16807 ) % 2147483647; return s/2147483647; };
}

// stars: [x, y, amplitude, fwhm, beta, clip level]
function makeField( w, h, stars, bg, noise, seed )
{
   var rnd = rng( seed ), img = new Float32Array( w*h );
   for ( var y = 0; y < h; ++y )
      for ( var x = 0; x < w; ++x )
      {
         var v = bg;
         stars.forEach( function( s )
         {
            var a = M.moffatAlpha( s[3], s[4] );
            v += s[2]*Math.pow( 1 + ( ( x - s[0] )*( x - s[0] ) + ( y - s[1] )*( y - s[1] ) )/( a*a ), -s[4] );
         } );
         img[y*w + x] = v;
      }
   stars.forEach( function( s )
   {
      for ( var y = 0; y < h; ++y )
         for ( var x = 0; x < w; ++x )
         {
            var k = y*w + x;
            if ( ( x - s[0] )*( x - s[0] ) + ( y - s[1] )*( y - s[1] ) < 900 && img[k] > s[5] )
               img[k] = s[5];
         }
   } );
   for ( var i = 0; i < w*h; ++i )
   {
      var g = Math.sqrt( -2*Math.log( rnd() ) )*Math.cos( 2*Math.PI*rnd() );
      img[i] = Math.min( 1, img[i] + noise*g );
   }
   return img;
}

function findStar( res, x, y )
{
   for ( var i = 0; i < res.restored.length; ++i )
      if ( Math.abs( res.restored[i].x - x ) < 2 && Math.abs( res.restored[i].y - y ) < 2 )
         return res.restored[i];
   return null;
}

var W = 400, H = 300, BG = 0.01;
var STARS = [
   [ 80, 80, 40, 3.5, 2.8, 1.0 ],      // clipped x40
   [ 300, 40, 2, 3.5, 2.8, 1.0 ],      // clipped x2
   [ 250, 100, 12, 4, 2.5, 0.9 ],      // clipped below 1 (flat-field falloff)
   [ 150, 200, 200, 3, 3.0, 0.85 ],    // heavily clipped
   [ 60, 250, 0.5, 3.5, 2.8, 1.0 ],    // not clipped
   [ 95, 92, 0.3, 3.5, 2.8, 1.0 ]      // not clipped, next to a clipped star
];
var original = makeField( W, H, STARS, BG, 0.002, 7 );

// Per-star shape (default).
var P = M.defaultParameters();
var data = Float32Array.from( original );
var mask = new Uint8Array( W*H );
var res = M.restoreImage( [ data ], W, H, P, quiet, mask );

check( res.restored.length === 4 && res.failed === 0, "four clipped stars restored, none failed" );
check( findStar( res, 60, 250 ) === null && findStar( res, 95, 92 ) === null, "unclipped stars are not touched" );
check( Math.abs( res.origMax - 1 ) < 1e-6, "origMax is the clip level" );

var s40 = findStar( res, 80, 80 ), s2 = findStar( res, 300, 40 );
check( s40 && s40.peak > 1, "x40 star rebuilt above the clip level" );

// Peak extrapolation over 20 noise realisations: median close, no runaway needles.
function peakSpread( A, fwhm, beta )
{
   var r = [];
   for ( var seed = 1; seed <= 20; ++seed )
   {
      var f = makeField( 101, 101, [ [ 50.3, 49.6, A, fwhm, beta, 1.0 ] ], BG, 0.002, seed*7919 );
      var res = M.restoreImage( [ f ], 101, 101, M.defaultParameters(), quiet, null );
      r.push( res.restored.length ? res.restored[0].peak/( A + BG ) : 0 );
   }
   r.sort( function( a, b ) { return a - b; } );
   return { med: r[10], lo: r[2], hi: r[17] };
}
[ [ 40, 3.5, 2.8 ], [ 200, 3, 3.0 ], [ 10, 4, 2.5 ] ].forEach( function( s )
{
   var q = peakSpread( s[0], s[1], s[2] );
   check( Math.abs( q.med - 1 ) < 0.1 && q.lo > 0.75 && q.hi < 1.35,
          "x" + s[0] + " star: peak ratio median " + q.med.toFixed( 3 ) + ", 10-90 % " + q.lo.toFixed( 3 ) + " - " + q.hi.toFixed( 3 ) );
} );
check( s2 && relErr( s2.peak, 2 + BG ) < 0.05, "x2 star peak within 5 % (" + ( s2 && s2.peak ) + ")" );
res.restored.forEach( function( s )
{
   check( s.peak >= s.clip, "rebuilt peak reaches the clip level at " + M.starPos( s.x, s.y ) );
} );

var lowered = 0, outsideChanged = 0;
for ( var i = 0; i < W*H; ++i )
{
   if ( data[i] < original[i] ) ++lowered;
   if ( !mask[i] && data[i] !== original[i] ) ++outsideChanged;
}
check( lowered === 0, "no pixel is made darker" );
check( outsideChanged === 0, "only masked pixels change" );
check( mask[200*W + 150] === 1 && mask[250*W + 60] === 0, "mask covers clipped cores only" );

// Fixed shape matching the true PSF recovers the x40 peak closely.
var Pf = M.defaultParameters();
Pf.shapeMode = 1; Pf.fixedFWHM = 3.5; Pf.fixedBeta = 2.8;
var resF = M.restoreImage( [ Float32Array.from( original ) ], W, H, Pf, quiet, null );
var f40 = findStar( resF, 80, 80 );
check( f40 && relErr( f40.peak, 40 + BG ) < 0.02, "fixed shape: x40 star peak within 2 % (" + ( f40 && f40.peak ) + ")" );



// ---- Real-star shape: core plus power-law halo (scattering), as in the owner's first dump ----
(function()
{
   var hw = 121, hh = 121, cx = 60.4, cy = 59.7, rnd = rng( 4242 );
   var aC = M.moffatAlpha( 8, 2.5 ), img = new Float32Array( hw*hh ), truth = 15 + 1.5 + BG;
   for ( var y = 0; y < hh; ++y )
      for ( var x = 0; x < hw; ++x )
      {
         var r2 = ( x - cx )*( x - cx ) + ( y - cy )*( y - cy );
         var v = BG + 15*Math.pow( 1 + r2/( aC*aC ), -2.5 ) + 1.5*Math.pow( 1 + r2/36, -1.4 );
         var g = Math.sqrt( -2*Math.log( rnd() ) )*Math.cos( 2*Math.PI*rnd() );
         img[y*hw + x] = Math.min( 0.92, v ) + 0.002*g;
      }
   var res = M.restoreImage( [ img ], hw, hh, M.defaultParameters(), quiet, null );
   var s = res.restored[0];
   check( res.restored.length === 1 && s.fwhm > 3 && s.peak/truth > 0.5 && s.peak/truth < 2,
          "halo star: no needle (FWHM " + ( s && s.fwhm.toFixed( 2 ) ) + ", peak x" + ( s && ( s.peak/truth ).toFixed( 2 ) ) + " of truth)" );
   var prev = Infinity, mono = true;
   for ( var r = 0; r <= 25; ++r )
   {
      var sum = 0, n = 0;
      for ( var y = 0; y < hh; ++y )
         for ( var x = 0; x < hw; ++x )
            if ( Math.floor( Math.sqrt( ( x - s.x )*( x - s.x ) + ( y - s.y )*( y - s.y ) ) ) === r ) { sum += img[y*hw + x]; ++n; }
      var m = sum/n;
      if ( m > prev*1.01 ) mono = false;
      prev = m;
   }
   check( mono, "halo star: rebuilt radial profile falls monotonically" );
} )();

// ---- Debug mode: only stars centred in the rectangle, one record each ----
var Pd = M.defaultParameters();
Pd.onlyRect = { x0: 60, y0: 60, x1: 100, y1: 100 };
Pd.debugOut = [];
var dd = Float32Array.from( original );
var resD = M.restoreImage( [ dd ], W, H, Pd, quiet, null );
check( resD.restored.length === 1 && findStar( resD, 80, 80 ) !== null, "debug: only the star inside the rectangle" );
var changedOutside = 0;
for ( var y = 0; y < H; ++y )
   for ( var x = 0; x < W; ++x )
      if ( ( x < 40 || x > 120 || y < 40 || y > 120 ) && dd[y*W + x] !== original[y*W + x] ) ++changedOutside;
check( changedOutside === 0, "debug: nothing changes far from the selected star" );
var rec = Pd.debugOut[0];
var rw = rec ? rec.rect.x1 - rec.rect.x0 + 1 : 0, rh = rec ? rec.rect.y1 - rec.rect.y0 + 1 : 0;
check( Pd.debugOut.length === 1 && rec.status === "restored" && rec.orig[0].length === rw*rh &&
       rec.restored[0].length === rw*rh && rec.region.length === rw*rh && rec.fit && rec.fitFirst &&
       rec.used[0].n === rec.used[0].xy.length, "debug: record holds crops, region, samples and fits" );
check( rec && rec.orig[0][ ( 80 - rec.rect.y0 )*rw + ( 80 - rec.rect.x0 ) ] === original[80*W + 80] &&
       rec.restored[0][ ( 80 - rec.rect.y0 )*rw + ( 80 - rec.rect.x0 ) ] > 1, "debug: crops are aligned with the image" );
var json = JSON.parse( JSON.stringify( rec ) );
check( json.fit.fwhm === rec.fit.fwhm, "debug: record survives JSON" );


// Brightest only: of two clipped stars in the rectangle, the one with the larger core.
var Pb = M.defaultParameters();
Pb.onlyRect = { x0: 0, y0: 0, x1: W, y1: H };
Pb.onlyBrightest = true;
Pb.debugOut = [];
var resB = M.restoreImage( [ Float32Array.from( original ) ], W, H, Pb, quiet, null );
check( resB.restored.length === 1 && findStar( resB, 150, 200 ) !== null && Pb.debugOut.length === 1,
       "debug: only the brightest star in the rectangle" );

// Cross-section and axis ticks.
var cs = M.crossSection( [ [ 0, 1, 0, 2, 3, 2 ] ], 3, 2, 1, 0.5 );
check( cs.x.join() === "-1,0,1" && cs.ch[0].join() === "1,2,1", "crossSection interpolates between rows" );
check( M.niceStep( 1, 5 ) === 0.2 && M.niceStep( 22, 6 ) === 5 && M.niceStep( 70, 10 ) === 10 && M.niceStep( 0.9, 6 ) === 0.2,
       "niceStep gives 1/2/5 steps" );

// ---- Colour: one PSF for all channels, colour taken from the wings ----
// fitMoffat recovers a known shape, amplitude and background from one full sample set.
var axs = [], ays = [], avs = [], aT = M.moffatAlpha( 4, 2.5 );
for ( var y = 0; y < 21; ++y )
   for ( var x = 0; x < 21; ++x )
   {
      axs.push( x ); ays.push( y );
      avs.push( 3*Math.pow( 1 + ( ( x - 10.3 )*( x - 10.3 ) + ( y - 9.8 )*( y - 9.8 ) )/( aT*aT ), -2.5 ) + 0.02 );
   }
var qT = M.fitMoffat( [ { xs: axs, ys: ays, vs: avs, weight: 1 } ], { x0: 10, y0: 10, fwhm: 3 }, M.defaultParameters(),
                      { maxShift: 3, maxFWHM: 40 } );
check( qT && Math.abs( qT.fwhm - 4 ) < 1e-3 && Math.abs( qT.beta - 2.5 ) < 1e-3 && Math.abs( qT.x0 - 10.3 ) < 1e-3 &&
       Math.abs( qT.ab[0].A - 3 ) < 1e-3 && Math.abs( qT.ab[0].B - 0.02 ) < 1e-4, "fitMoffat recovers a known profile" );

// amps: true peak amplitude per channel; clips: clip level per channel.
function colourCase( name, amps, clips, tol )
{
   var cw = 120, ch = 120, cx = 60, cy = 60;
   var chans = amps.map( function( a, c )
   {
      return makeField( cw, ch, [ [ cx, cy, a, 4, 2.6, clips[c] ] ], BG, 0.0015, 11 + c );
   } );
   var r = M.restoreImage( chans, cw, ch, M.defaultParameters(), quiet, null );
   check( r.restored.length === 1, name + ": one star restored" );
   if ( r.restored.length !== 1 )
      return;
   var pk = r.restored[0].peaks;
   for ( var c = 1; c < amps.length; ++c )
      check( relErr( pk[c]/pk[0], amps[c]/amps[0] ) < tol,
             name + ": peak ratio ch" + c + "/ch0 " + ( pk[c]/pk[0] ).toFixed( 3 ) + " vs " + ( amps[c]/amps[0] ).toFixed( 3 ) );
   // No colour fringe: the core has the same colour at the centre and at its edge.
   function ratio( x, y, c ) { return ( chans[c][y*cw + x] - BG )/( chans[0][y*cw + x] - BG ); }
   for ( var c = 1; c < amps.length; ++c )
   {
      var mid = ratio( cx, cy, c );
      check( relErr( mid, amps[c]/amps[0] ) < tol, name + ": centre colour ch" + c + " " + mid.toFixed( 3 ) );
      [ 2, 3, 4 ].forEach( function( d )
      {
         check( relErr( ratio( cx + d, cy, c ), mid ) < tol,
                name + ": no fringe at r=" + d + " ch" + c + " " + ratio( cx + d, cy, c ).toFixed( 3 ) );
      } );
   }
}
colourCase( "all channels clipped", [ 40, 28, 16 ], [ 1, 1, 1 ], 0.03 );
colourCase( "only red clipped", [ 6, 2.5, 0.6 ], [ 1, 1, 1 ], 0.03 );
colourCase( "channels clip at different levels", [ 20, 30, 12 ], [ 1, 0.8, 0.9 ], 0.03 );

// ---- Output stage: one factor for the whole image, maximum 1 ----
var lin = Float32Array.from( data );
var kl = M.finishChannels( [ lin ], W*H );
var maxLin = 0, ratioOk = true;
for ( var i = 0; i < W*H; ++i )
{
   maxLin = Math.max( maxLin, lin[i] );
   if ( Math.abs( lin[i] - data[i]*kl ) > 1e-6*Math.max( 1, data[i] ) ) ratioOk = false;
}
check( Math.abs( maxLin - 1 ) < 1e-6 && ratioOk, "output: single scale factor, maximum 1" );
check( Math.abs( kl*res.restored.reduce( function( m, s ) { return Math.max( m, s.peak ); }, 0 ) - 1 ) < 1e-3,
       "output: scale is 1/brightest rebuilt peak" );
var r = Float32Array.from( [ 0.1, 3.0, 50.0 ] ), g = Float32Array.from( [ 0.05, 1.5, 25.0 ] );
M.finishChannels( [ r, g ], 3 );
check( Math.abs( r[0]/g[0] - 2 ) < 1e-6 && Math.abs( r[2] - 1 ) < 1e-7, "output keeps channel ratios" );
var unchanged = Float32Array.from( [ 0.2, 0.9 ] );
check( M.finishChannels( [ unchanged ], 2 ) === 1 && unchanged[1] === Float32Array.from( [ 0.9 ] )[0],
       "output: nothing above 1 means no scaling" );

// Nothing clipped: image comes back unchanged.
var clean = makeField( 120, 80, [ [ 60, 40, 0.4, 3, 2.5, 1 ] ], BG, 0.002, 3 );
var cleanCopy = Float32Array.from( clean );
var resC = M.restoreImage( [ clean ], 120, 80, M.defaultParameters(), quiet, null );
var same = true;
for ( var i = 0; i < clean.length; ++i ) if ( clean[i] !== cleanCopy[i] ) same = false;
check( resC.restored.length === 0 && same, "image without clipped stars is unchanged" );

log( "selftest: " + passed + " passed, " + failures + " failed" );
if ( failures > 0 )
   throw new Error( "selftest failed" );
