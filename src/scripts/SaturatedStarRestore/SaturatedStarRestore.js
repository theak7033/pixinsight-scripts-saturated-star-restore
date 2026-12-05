#engine v8
#feature-id    SaturatedStarRestore : Utilities > SaturatedStarRestore
#feature-info  Rebuilds clipped star cores in linear images by fitting a Moffat profile to the unsaturated wings of each saturated star.

#include <pjsr/StdButton.jsh>
#include <pjsr/StdIcon.jsh>
#include <pjsr/TextAlign.jsh>
#include <pjsr/UndoFlag.jsh>

CoreApplication.ensureMinimumVersion( 1, 9, 4 );

#define TITLE   "SaturatedStarRestore"
#define VERSION "0.1.5"

// BEGIN portable star math
function defaultParameters()
{
   return {
      detectFraction: 0.30,   // components are searched above this fraction of channel max
      plateauTol:     0.03,   // pixels within this fraction of the local peak form the plateau
      minPlateau:     5,      // min plateau pixels to treat a star as clipped
      linearLimit:    0.85,   // pixels above this fraction of the plateau are not trusted
      dilate:         1,      // extra px replaced around the untrusted core
      wingWidth:      0,      // fit annulus width in px (0 = auto)
      shapeMode:      0,      // 0 = per-star FWHM/beta, 1 = fixed FWHM/beta
      fixedFWHM:      3.0,
      fixedBeta:      2.5,
      rejectSigma:    3.0,
      createMask:     false,
      onlyRect:       null,   // { x0, y0, x1, y1 }: process only stars centred inside
      onlyBrightest:  false,  // with onlyRect: only the star with the largest clipped core
      debugOut:       null    // array: receives one debug record per processed star
   };
}

function starPos( x, y )
{
   return "(" + x.toFixed( 1 ) + ", " + y.toFixed( 1 ) + ")";
}

function moffatAlpha( fwhm, beta )
{
   return fwhm/(2*Math.sqrt( Math.pow( 2, 1/beta ) - 1 ));
}

function nelderMead( f, x0, steps, maxIter, tol )
{
   var n = x0.length, simplex = [], values = [];
   simplex.push( x0.slice() );
   for ( var i = 0; i < n; ++i )
   {
      var p = x0.slice();
      p[i] += steps[i];
      simplex.push( p );
   }
   for ( var i = 0; i <= n; ++i )
      values.push( f( simplex[i] ) );

   for ( var it = 0; it < maxIter; ++it )
   {
      var order = [];
      for ( var i = 0; i <= n; ++i ) order.push( i );
      order.sort( function( a, b ) { return values[a] - values[b]; } );
      simplex = order.map( function( i ) { return simplex[i]; } );
      values = order.map( function( i ) { return values[i]; } );

      if ( Math.abs( values[n] - values[0] ) <= tol*(Math.abs( values[0] ) + 1e-30) )
         break;

      var c = new Array( n );
      for ( var j = 0; j < n; ++j )
      {
         c[j] = 0;
         for ( var i = 0; i < n; ++i ) c[j] += simplex[i][j];
         c[j] /= n;
      }
      var lerp = function( t )
      {
         var p = new Array( n );
         for ( var j = 0; j < n; ++j ) p[j] = c[j] + t*(simplex[n][j] - c[j]);
         return p;
      };

      var xr = lerp( -1 ), fr = f( xr );
      if ( fr < values[0] )
      {
         var xe = lerp( -2 ), fe = f( xe );
         if ( fe < fr ) { simplex[n] = xe; values[n] = fe; }
         else { simplex[n] = xr; values[n] = fr; }
      }
      else if ( fr < values[n-1] )
      {
         simplex[n] = xr; values[n] = fr;
      }
      else
      {
         var xc = (fr < values[n]) ? lerp( -0.5 ) : lerp( 0.5 ), fc = f( xc );
         if ( fc < Math.min( fr, values[n] ) )
         {
            simplex[n] = xc; values[n] = fc;
         }
         else
         {
            for ( var i = 1; i <= n; ++i )
            {
               for ( var j = 0; j < n; ++j )
                  simplex[i][j] = simplex[0][j] + 0.5*(simplex[i][j] - simplex[0][j]);
               values[i] = f( simplex[i] );
            }
         }
      }
   }
   var best = 0;
   for ( var i = 1; i <= n; ++i ) if ( values[i] < values[best] ) best = i;
   return { x: simplex[best], f: values[best] };
}

// Fits one Moffat shape (x0, y0, fwhm, beta) to several sample sets, one per channel.
// Each set gets its own A and B, solved linearly for every trial shape (variable projection).
// sets: [{ xs, ys, vs, weight }]. Returns { x0, y0, fwhm, beta, ab: [{ A, B, sse }], cost }.
function fitMoffat( sets, init, P, bounds )
{
   var fixedShape = P.shapeMode == 1;

   function unpack( p )
   {
      return { x0: p[0], y0: p[1],
               fwhm: fixedShape ? P.fixedFWHM : p[2],
               beta: fixedShape ? P.fixedBeta : p[3] };
   }

   function solveSet( q, set )
   {
      var a2 = 1/Math.pow( moffatAlpha( q.fwhm, q.beta ), 2 );
      var n = set.xs.length, Smm = 0, Sm = 0, Smv = 0, Sv = 0, Svv = 0;
      for ( var i = 0; i < n; ++i )
      {
         var dx = set.xs[i] - q.x0, dy = set.ys[i] - q.y0;
         var m = Math.pow( 1 + ( dx*dx + dy*dy )*a2, -q.beta );
         var v = set.vs[i];
         Smm += m*m; Sm += m; Smv += m*v; Sv += v; Svv += v*v;
      }
      var det = Smm*n - Sm*Sm;
      var A = Math.abs( det ) > 1e-30 ? ( Smv*n - Sm*Sv )/det : -1;
      if ( A < 0 )
         return { A: 0, B: Sv/n, sse: Svv - Sv*Sv/n };
      var B = ( Smm*Sv - Sm*Smv )/det;
      return { A: A, B: B, sse: Svv - 2*A*Smv - 2*B*Sv + A*A*Smm + 2*A*B*Sm + B*B*n };
   }

   function evaluate( p )
   {
      var q = unpack( p );
      if ( !fixedShape && ( q.beta < 1.01 || q.beta > 12 || q.fwhm < 0.5 || q.fwhm > bounds.maxFWHM ) )
         return null;
      var cost = 0, anyA = false, ab = [];
      for ( var s = 0; s < sets.length; ++s )
      {
         var r = solveSet( q, sets[s] );
         ab.push( r );
         cost += sets[s].weight*r.sse;
         if ( r.A > 0 ) anyA = true;
      }
      if ( !anyA )
         return null;
      var d = Math.sqrt( ( q.x0 - init.x0 )*( q.x0 - init.x0 ) + ( q.y0 - init.y0 )*( q.y0 - init.y0 ) );
      if ( d > bounds.maxShift ) cost *= 1 + ( d - bounds.maxShift )*1e3;
      q.ab = ab; q.cost = cost;
      return q;
   }

   function cost( p )
   {
      var q = evaluate( p );
      return q === null ? 1e30 : q.cost;
   }

   var p0 = fixedShape ? [ init.x0, init.y0 ] : [ init.x0, init.y0, init.fwhm, init.beta || 2.5 ];
   var st = fixedShape ? [ 0.7, 0.7 ] : [ 0.7, 0.7, 0.4*init.fwhm, 1.0 ];
   var r = nelderMead( cost, p0, st, 800, 1e-10 );
   // Restart once from the optimum: Nelder-Mead may stall on a degenerate simplex.
   r = nelderMead( cost, r.x, st.map( function( v ) { return 0.3*v; } ), 800, 1e-12 );
   return r.f >= 1e30 ? null : evaluate( r.x );
}

function moffatValue( q, A, B, x, y )
{
   var a2 = 1/Math.pow( moffatAlpha( q.fwhm, q.beta ), 2 );
   var dx = x - q.x0, dy = y - q.y0;
   return A*Math.pow( 1 + ( dx*dx + dy*dy )*a2, -q.beta ) + B;
}

function median( a )
{
   var b = Array.prototype.slice.call( a ).sort( function( x, y ) { return x - y; } );
   var k = b.length >> 1;
   return (b.length & 1) ? b[k] : 0.5*(b[k-1] + b[k]);
}

// Sets bit `bit` in core[] for the untrusted pixels of every clipped star of one channel.
// Returns the channel maximum.
function markClippedCores( data, w, h, P, core, bit )
{
   var N = w*h;
   var maxv = 0;
   for ( var i = 0; i < N; ++i ) if ( data[i] > maxv ) maxv = data[i];
   var detect = P.detectFraction*maxv;

   var label = new Uint8Array( N );
   var stack = new Int32Array( N );
   for ( var i = 0; i < N; ++i )
   {
      if ( label[i] != 0 || !( data[i] >= detect ) )
         continue;
      var sp = 0, pix = [];
      stack[sp++] = i; label[i] = 1;
      while ( sp > 0 )
      {
         var k = stack[--sp];
         pix.push( k );
         var x = k % w, y = ( k - x )/w;
         for ( var dy = -1; dy <= 1; ++dy )
         {
            var yy = y + dy;
            if ( yy < 0 || yy >= h ) continue;
            for ( var dx = -1; dx <= 1; ++dx )
            {
               var xx = x + dx;
               if ( xx < 0 || xx >= w ) continue;
               var kk = yy*w + xx;
               if ( label[kk] == 0 && data[kk] >= detect )
               {
                  label[kk] = 1;
                  stack[sp++] = kk;
               }
            }
         }
      }
      // A clipped star has a flat top: many pixels close to its own peak.
      var peak = 0, plat = 0;
      for ( var j = 0; j < pix.length; ++j ) if ( data[pix[j]] > peak ) peak = data[pix[j]];
      for ( var j = 0; j < pix.length; ++j ) if ( data[pix[j]] >= peak*( 1 - P.plateauTol ) ) ++plat;
      if ( plat < P.minPlateau )
         continue;
      for ( var j = 0; j < pix.length; ++j )
         if ( data[pix[j]] >= peak*P.linearLimit )
            core[pix[j]] |= bit;
   }
   return maxv;
}

// Groups core pixels into stars (8-connectivity) and grows them by P.dilate pixels.
function labelStars( core, w, h, P )
{
   var N = w*h;
   var starId = new Int32Array( N );
   var stack = new Int32Array( N );
   var stars = [];
   for ( var i = 0; i < N; ++i )
   {
      if ( core[i] == 0 || starId[i] != 0 )
         continue;
      var id = stars.length + 1, sp = 0, cnt = 0, sx = 0, sy = 0;
      stack[sp++] = i; starId[i] = id;
      while ( sp > 0 )
      {
         var k = stack[--sp];
         var x = k % w, y = ( k - x )/w;
         sx += x; sy += y; ++cnt;
         for ( var dy = -1; dy <= 1; ++dy )
         {
            var yy = y + dy;
            if ( yy < 0 || yy >= h ) continue;
            for ( var dx = -1; dx <= 1; ++dx )
            {
               var xx = x + dx;
               if ( xx < 0 || xx >= w ) continue;
               var kk = yy*w + xx;
               if ( core[kk] != 0 && starId[kk] == 0 )
               {
                  starId[kk] = id;
                  stack[sp++] = kk;
               }
            }
         }
      }
      stars.push( { id: id, count: cnt, cx: sx/cnt, cy: sy/cnt, rCore: Math.sqrt( cnt/Math.PI ) } );
   }

   // Alternating 8/4 connectivity approximates a disk.
   for ( var it = 0; it < P.dilate; ++it )
   {
      var src = new Int32Array( starId );
      var eight = ( it & 1 ) == 0;
      for ( var y = 0; y < h; ++y )
         for ( var x = 0; x < w; ++x )
         {
            var k = y*w + x;
            if ( src[k] != 0 ) continue;
            for ( var dy = -1; dy <= 1 && starId[k] == 0; ++dy )
               for ( var dx = -1; dx <= 1; ++dx )
               {
                  if ( !eight && dx != 0 && dy != 0 ) continue;
                  var xx = x + dx, yy = y + dy;
                  if ( xx < 0 || yy < 0 || xx >= w || yy >= h ) continue;
                  var s = src[yy*w + xx];
                  if ( s != 0 ) { starId[k] = s; break; }
               }
         }
   }
   return { starId: starId, stars: stars };
}

function debugFit( q )
{
   if ( q === null )
      return null;
   return { x0: q.x0, y0: q.y0, fwhm: q.fwhm, beta: q.beta, cost: q.cost,
            ab: q.ab.map( function( t ) { return { A: t.A, B: t.B, sse: t.sse }; } ) };
}

// Copies the window [x0,x1]x[y0,y1] of every channel into plain arrays (row-major).
function cropChannels( chans, w, x0, y0, x1, y1 )
{
   return chans.map( function( ch )
   {
      var out = [];
      for ( var y = y0; y <= y1; ++y )
         for ( var x = x0; x <= x1; ++x )
            out.push( ch[y*w + x] );
      return out;
   } );
}

// Restores all channels together. chans: array of Float32Array (w*h), modified in place.
// One star has one PSF: the shape is shared, each channel gets its own A and B. A channel
// that is not clipped in a star also contributes that star's core, and keeps its own data there.
function restoreImage( chans, w, h, P, log, coreOut )
{
   var nc = chans.length, N = w*h;
   var core = new Uint8Array( N ), origMax = 0;
   for ( var c = 0; c < nc; ++c )
      origMax = Math.max( origMax, markClippedCores( chans[c], w, h, P, core, 1 << c ) );

   var lab = labelStars( core, w, h, P );
   var starId = lab.starId, stars = lab.stars;
   if ( P.onlyRect )
   {
      var OR0 = P.onlyRect;
      stars = stars.filter( function( S ) { return S.cx >= OR0.x0 && S.cx < OR0.x1 && S.cy >= OR0.y0 && S.cy < OR0.y1; } );
      if ( P.onlyBrightest && stars.length > 1 )
         stars = [ stars.reduce( function( a, b ) { return b.count > a.count ? b : a; } ) ];
   }

   var nOk = 0, nFail = 0, results = [];
   for ( var si = 0; si < stars.length; ++si )
   {
      var S = stars[si];
      var OR = P.onlyRect;
      if ( OR && ( S.cx < OR.x0 || S.cx >= OR.x1 || S.cy < OR.y0 || S.cy >= OR.y1 ) )
         continue;
      var ww = P.wingWidth > 0 ? P.wingWidth : Math.max( 8, 0.6*S.rCore );
      var R = S.rCore + P.dilate + ww;
      var x0 = Math.max( 0, Math.floor( S.cx - R ) ), x1 = Math.min( w - 1, Math.ceil( S.cx + R ) );
      var y0 = Math.max( 0, Math.floor( S.cy - R ) ), y1 = Math.min( h - 1, Math.ceil( S.cy + R ) );

      var dbg = null;
      if ( P.debugOut )
      {
         var mk = [];
         for ( var y = y0; y <= y1; ++y )
            for ( var x = x0; x <= x1; ++x )
            {
               var id = starId[y*w + x];
               mk.push( id == 0 ? 0 : ( id == S.id ? 1 : 2 ) );
            }
         dbg = { cx: S.cx, cy: S.cy, rCore: S.rCore, R: R, rect: { x0: x0, y0: y0, x1: x1, y1: y1 },
                 status: "restored", reason: "", orig: cropChannels( chans, w, x0, y0, x1, y1 ), region: mk };
         P.debugOut.push( dbg );
      }

      // Which channels are clipped in this star, and their highest value there.
      var clipBits = 0, clipVal = [];
      for ( var c = 0; c < nc; ++c ) clipVal.push( 0 );
      for ( var y = y0; y <= y1; ++y )
         for ( var x = x0; x <= x1; ++x )
         {
            var k = y*w + x;
            if ( starId[k] != S.id ) continue;
            clipBits |= core[k];
            for ( var c = 0; c < nc; ++c ) clipVal[c] = Math.max( clipVal[c], chans[c][k] );
         }

      // Samples per channel: every pixel valid in that channel, i.e. below its own linearity
      // limit and farther than P.dilate from its own clipped core. Other stars are excluded.
      var nearOwnCore = function( x, y, bit )
      {
         var d = P.dilate;
         for ( var yy = Math.max( 0, y - d ); yy <= Math.min( h - 1, y + d ); ++yy )
            for ( var xx = Math.max( 0, x - d ); xx <= Math.min( w - 1, x + d ); ++xx )
               if ( ( xx - x )*( xx - x ) + ( yy - y )*( yy - y ) <= d*d && ( core[yy*w + xx] & bit ) != 0 )
                  return true;
         return false;
      };
      var sets = [];
      for ( var c = 0; c < nc; ++c )
      {
         var bit = 1 << c;
         var clipped = ( clipBits & bit ) != 0;
         var lim = clipped ? P.linearLimit*clipVal[c] : Infinity;
         var set = { xs: [], ys: [], vs: [], weight: 1, clipped: clipped };
         for ( var y = y0; y <= y1; ++y )
            for ( var x = x0; x <= x1; ++x )
            {
               var dx = x - S.cx, dy = y - S.cy;
               if ( dx*dx + dy*dy > R*R ) continue;
               var k = y*w + x, id = starId[k], v = chans[c][k];
               if ( isNaN( v ) || ( id != 0 && id != S.id ) || !( v < lim ) ) continue;
               if ( clipped && nearOwnCore( x, y, bit ) ) continue;
               set.xs.push( x ); set.ys.push( y ); set.vs.push( v );
            }
         var vmax = 0;
         for ( var i = 0; i < set.vs.length; ++i ) vmax = Math.max( vmax, Math.abs( set.vs[i] ) );
         set.weight = vmax > 0 ? 1/( vmax*vmax ) : 0;
         sets.push( set );
      }

      var nWing = 0;
      for ( var c = 0; c < nc; ++c ) if ( sets[c].clipped ) nWing = Math.max( nWing, sets[c].xs.length );
      if ( dbg )
      {
         dbg.clipBits = clipBits;
         dbg.clipVal = clipVal.slice();
         dbg.used = sets.map( function( set )
         {
            return { clipped: set.clipped, n: set.xs.length, xy: set.xs.map( function( x, i ) { return [ x, set.ys[i] ]; } ) };
         } );
      }
      if ( nWing < 20 )
      {
         if ( dbg ) { dbg.status = "skipped"; dbg.reason = "too few wing pixels"; }
         ++nFail;
         log( "  star at " + starPos( S.cx, S.cy ) + ": too few wing pixels (" + nWing + "), skipped" );
         continue;
      }

      var init = { x0: S.cx, y0: S.cy, fwhm: Math.max( 1.5, 1.2*S.rCore ) };
      var bounds = { maxShift: Math.max( 1.5, 0.5*S.rCore ), maxFWHM: 4*R };
      var q = fitMoffat( sets, init, P, bounds );
      if ( dbg ) dbg.fitFirst = debugFit( q );

      // Weight each channel by its residual noise, reject outliers (neighbour stars,
      // spikes) and refit once.
      if ( q !== null )
      {
         var refit = false;
         for ( var c = 0; c < nc; ++c )
         {
            var set = sets[c], ab = q.ab[c];
            if ( set.xs.length < 20 ) continue;
            var res = set.vs.map( function( v, i ) { return v - moffatValue( q, ab.A, ab.B, set.xs[i], set.ys[i] ); } );
            var med = median( res );
            var sigma = 1.4826*median( res.map( function( r ) { return Math.abs( r - med ); } ) );
            if ( !( sigma > 0 ) ) continue;
            set.weight = 1/( sigma*sigma );
            refit = true;
            if ( P.rejectSigma > 0 )
            {
               var keep = [];
               for ( var i = 0; i < res.length; ++i )
                  if ( Math.abs( res[i] - med ) <= P.rejectSigma*sigma ) keep.push( i );
               if ( keep.length >= 20 )
               {
                  set.xs = keep.map( function( i ) { return set.xs[i]; } );
                  set.ys = keep.map( function( i ) { return set.ys[i]; } );
                  set.vs = keep.map( function( i ) { return set.vs[i]; } );
               }
            }
         }
         if ( refit )
         {
            var q2 = fitMoffat( sets, { x0: q.x0, y0: q.y0, fwhm: q.fwhm, beta: q.beta }, P, bounds );
            if ( q2 !== null ) q = q2;
         }
         if ( dbg ) dbg.weights = sets.map( function( set ) { return set.weight; } );
      }
      if ( dbg ) dbg.fit = debugFit( q );

      var bad = q === null;
      for ( var c = 0; c < nc && !bad; ++c )
         if ( sets[c].clipped && q.ab[c].A + q.ab[c].B < clipVal[c] ) bad = true;
      if ( bad )
      {
         if ( dbg ) { dbg.status = "skipped"; dbg.reason = "fit does not reach the clip level"; }
         ++nFail;
         log( "  star at " + starPos( S.cx, S.cy ) + ": fit does not reach the clip level, skipped" );
         continue;
      }

      var a2 = 1/Math.pow( moffatAlpha( q.fwhm, q.beta ), 2 );
      for ( var y = y0; y <= y1; ++y )
         for ( var x = x0; x <= x1; ++x )
         {
            var k = y*w + x;
            if ( starId[k] != S.id ) continue;
            var dx = x - q.x0, dy = y - q.y0;
            var m = Math.pow( 1 + ( dx*dx + dy*dy )*a2, -q.beta );
            for ( var c = 0; c < nc; ++c )
            {
               if ( !sets[c].clipped ) continue;
               var v = q.ab[c].A*m + q.ab[c].B;
               if ( v > chans[c][k] ) chans[c][k] = v;
            }
            if ( coreOut ) coreOut[k] = 1;
         }

      if ( dbg ) dbg.restored = cropChannels( chans, w, x0, y0, x1, y1 );
      var peaks = q.ab.map( function( t ) { return t.A + t.B; } );
      var peak = 0, clip = 0;
      for ( var c = 0; c < nc; ++c ) if ( sets[c].clipped && peaks[c] > peak ) { peak = peaks[c]; clip = clipVal[c]; }
      ++nOk;
      results.push( { x: q.x0, y: q.y0, fwhm: q.fwhm, beta: q.beta, peak: peak, clip: clip, peaks: peaks } );
      log( "  star at " + starPos( q.x0, q.y0 ) + ": FWHM " + q.fwhm.toFixed( 2 ) + " px, beta " +
           q.beta.toFixed( 2 ) + ", peaks " + peaks.map( function( p ) { return p.toFixed( 4 ); } ).join( " / " ) +
           " (x" + ( peak/clip ).toFixed( 1 ) + ")" );
   }

   log( "  " + nOk + " clipped stars restored, " + nFail + " skipped" );
   return { restored: results, failed: nFail, origMax: origMax };
}

// Divides every channel by the brightest rebuilt value so the image fits [0,1] again.
// Returns the scale factor applied to the whole image.
function finishChannels( chans, N )
{
   var newMax = 0;
   for ( var c = 0; c < chans.length; ++c )
      for ( var i = 0; i < N; ++i ) if ( chans[c][i] > newMax ) newMax = chans[c][i];
   var s = newMax > 1 ? 1/newMax : 1;
   if ( s != 1 )
      for ( var c = 0; c < chans.length; ++c )
         for ( var i = 0; i < N; ++i ) chans[c][i] *= s;
   return s;
}

// Horizontal cross-section through (cx, cy) of row-major crops, interpolated between rows.
// Returns { x: offsets from cx in px, ch: one array of values per channel }.
function crossSection( crops, rw, rh, cx, cy )
{
   var y0 = Math.max( 0, Math.min( rh - 2, Math.floor( cy ) ) ), t = Math.max( 0, Math.min( 1, cy - y0 ) );
   var xs = [];
   for ( var x = 0; x < rw; ++x ) xs.push( x - cx );
   return { x: xs, ch: crops.map( function( a )
   {
      var out = [];
      for ( var x = 0; x < rw; ++x ) out.push( ( 1 - t )*a[y0*rw + x] + t*a[( y0 + 1 )*rw + x] );
      return out;
   } ) };
}

// Tick step of 1, 2 or 5 times a power of ten giving about n intervals over range.
function niceStep( range, n )
{
   if ( !( range > 0 ) ) return 1;
   var raw = range/n, p = Math.pow( 10, Math.floor( Math.log( raw )/Math.LN10 ) ), f = raw/p;
   return ( f <= 1 ? 1 : f <= 2 ? 2 : f <= 5 ? 5 : 10 )*p;
}
// END portable star math

var params = defaultParameters();
params.view = null;
params.debugDir = File.extractDrive( #__FILE__ ) + File.extractDirectory( #__FILE__ ) + "/debug";

function uniqueWindowId( base )
{
   var id = base;
   for ( var n = 1; !ImageWindow.windowById( id ).isNull; ++n )
      id = base + "_" + n;
   return id;
}

function copyMetadata( srcWindow, dstWindow )
{
   try
   {
      dstWindow.keywords = srcWindow.keywords;
   }
   catch ( e )
   {
      console.warningln( "Could not copy FITS keywords: " + ( e && e.message ? e.message : String( e ) ) );
   }
   try
   {
      dstWindow.copyAstrometricSolution( srcWindow );
   }
   catch ( e )
   {
   }
}

// Spot-checks a few pixels, because bulk sample transfer with typed arrays is not verified yet.
function samplesMatch( img, a, c )
{
   var w = img.width, h = img.height;
   var pts = [ [ 0, 0 ], [ w - 1, h - 1 ], [ w >> 1, h >> 1 ], [ w >> 2, (3*h) >> 2 ] ];
   for ( var i = 0; i < pts.length; ++i )
   {
      var x = pts[i][0], y = pts[i][1];
      if ( Math.abs( img.sample( x, y, c ) - a[y*w + x] ) > 1e-6 )
         return false;
   }
   return true;
}

function readChannel( img, c )
{
   var rect = new Rect( 0, 0, img.width, img.height );
   try
   {
      var a = new Float32Array( img.width*img.height );
      img.getSamples( a, rect, c );
      if ( samplesMatch( img, a, c ) )
         return a;
   }
   catch ( e )
   {
   }
   var b = [];
   img.getSamples( b, rect, c );
   return Float32Array.from( b );
}

function writeChannel( img, a, c )
{
   var rect = new Rect( 0, 0, img.width, img.height );
   try
   {
      img.setSamples( a, rect, c );
      if ( samplesMatch( img, a, c ) )
         return;
   }
   catch ( e )
   {
   }
   img.setSamples( Array.from( a ), rect, c );
}

function newFloatWindow( srcWindow, id, channels, w, h, nc, isColor )
{
   var win = new ImageWindow( w, h, nc, 32, true, isColor, uniqueWindowId( id ) );
   var view = win.mainView;
   view.beginProcess( UndoFlag_NoSwapFile );
   for ( var c = 0; c < nc; ++c )
      writeChannel( view.image, channels[c], c );
   view.endProcess();
   copyMetadata( srcWindow, win );
   win.show();
   return win;
}

// Draws a cross-section plot into a new 8-bit RGB window. sec: crossSection() result.
function showProfilePlot( id, title, sec, yMax )
{
   var W = 900, H = 520, L = 80, Rm = 20, T = 44, B = 56;
   var colors = sec.ch.length == 3 ? [ 0xffff5050, 0xff50d050, 0xff5090ff ] : [ 0xffe0e0e0 ];
   var names = sec.ch.length == 3 ? [ "R", "G", "B" ] : [ "L" ];
   var xMin = sec.x[0], xMax = sec.x[sec.x.length - 1];
   var px = function( x ) { return L + ( x - xMin )/( xMax - xMin )*( W - L - Rm ); };
   var py = function( y ) { return H - B - y/yMax*( H - T - B ); };

   var bmp = new Bitmap( W, H );
   bmp.fill( 0xff1c1c1c );
   var g = new Graphics( bmp );
   g.antialiasing = true;
   g.font = new Font( "Helvetica", 10 );

   var ys = niceStep( yMax, 6 );
   var digits = ys >= 1 ? 0 : Math.min( 4, Math.ceil( -Math.log( ys )/Math.LN10 ) );
   for ( var y = 0; y <= yMax*1.0001; y += ys )
   {
      g.pen = new Pen( 0xff383838, 1 );
      g.drawLine( L, py( y ), W - Rm, py( y ) );
      g.pen = new Pen( 0xffb0b0b0, 1 );
      g.drawText( 8, py( y ) + 4, y.toFixed( digits ) );
   }
   var xs = niceStep( xMax - xMin, 10 );
   for ( var x = Math.ceil( xMin/xs )*xs; x <= xMax; x += xs )
   {
      g.pen = new Pen( 0xff383838, 1 );
      g.drawLine( px( x ), T, px( x ), H - B );
      g.pen = new Pen( 0xffb0b0b0, 1 );
      g.drawText( px( x ) - 8, H - B + 18, x.toFixed( 0 ) );
   }
   g.pen = new Pen( 0xff909090, 1 );
   g.drawLine( L, H - B, W - Rm, H - B );
   g.drawLine( L, T, L, H - B );

   for ( var c = 0; c < sec.ch.length; ++c )
   {
      g.pen = new Pen( colors[c], 2 );
      for ( var i = 1; i < sec.x.length; ++i )
         g.drawLine( px( sec.x[i - 1] ), py( sec.ch[c][i - 1] ), px( sec.x[i] ), py( sec.ch[c][i] ) );
      g.drawText( W - Rm - 30*( sec.ch.length - c ), T - 14, names[c] );
   }
   g.pen = new Pen( 0xffe0e0e0, 1 );
   g.drawText( L, T - 14, title );
   g.drawText( ( W - L )/2 + L - 60, H - 12, "distance from centre, px" );
   g.end();

   var win = new ImageWindow( W, H, 3, 8, false, true, uniqueWindowId( id ) );
   win.mainView.beginProcess( UndoFlag_NoSwapFile );
   win.mainView.image.blend( bmp );
   win.mainView.endProcess();
   win.show();
   return win;
}

// Before/after cross-sections of the debug star, in the original linear units.
function showDebugPlots( view, rec )
{
   var rw = rec.rect.x1 - rec.rect.x0 + 1, rh = rec.rect.y1 - rec.rect.y0 + 1;
   var cx = ( rec.fit ? rec.fit.x0 : rec.cx ) - rec.rect.x0, cy = ( rec.fit ? rec.fit.y0 : rec.cy ) - rec.rect.y0;
   var where = " at (" + ( cx + rec.rect.x0 ).toFixed( 1 ) + ", " + ( cy + rec.rect.y0 ).toFixed( 1 ) + ")";
   var maxOf = function( sec ) { return sec.ch.reduce( function( m, a ) { return Math.max( m, Math.max.apply( null, a ) ); }, 0 ); };
   var before = crossSection( rec.orig, rw, rh, cx, cy );
   showProfilePlot( view.id + "_profile_before", "Before" + where + ", max " + maxOf( before ).toFixed( 4 ),
                    before, maxOf( before )*1.05 );
   if ( rec.restored )
   {
      var after = crossSection( rec.restored, rw, rh, cx, cy );
      showProfilePlot( view.id + "_profile_after", "After" + where + ", max " + maxOf( after ).toFixed( 4 ) +
                       ( rec.fit ? ", FWHM " + rec.fit.fwhm.toFixed( 2 ) + " px, beta " + rec.fit.beta.toFixed( 2 ) : "" ),
                       after, maxOf( after )*1.05 );
   }
}

// Writes the debug records as JSON; returns the file path.
function writeDebugFile( view, rect, chans, w, scale, origMax, records )
{
   records.forEach( function( d )
   {
      if ( d.status == "restored" )
         d.final = cropChannels( chans, w, d.rect.x0, d.rect.y0, d.rect.x1, d.rect.y1 );
   } );
   var keys = Object.keys( defaultParameters() ).filter( function( k ) { return k != "onlyRect" && k != "debugOut" && k != "onlyBrightest"; } );
   var P = {};
   keys.forEach( function( k ) { P[k] = params[k]; } );
   var doc = { script: TITLE, version: VERSION, image: view.id, width: w, height: chans.length ? chans[0].length/w : 0,
               channels: chans.length, preview: rect, params: P, origMax: origMax, scale: scale, stars: records };

   if ( !File.directoryExists( params.debugDir ) )
      File.createDirectory( params.debugDir, true );
   var stamp = ( new Date() ).toISOString().replace( /[-:]/g, "" ).replace( "T", "_" ).substring( 0, 15 );
   var path = params.debugDir + "/" + view.id + "_" + rect.x0 + "_" + rect.y0 + "_" + stamp + ".json";
   File.writeTextFile( path, JSON.stringify( doc ) );
   return path;
}

function processView( view )
{
   // A preview selects debug mode: only stars centred inside it, plus a JSON dump.
   var rect = null;
   if ( view.isPreview )
   {
      var r0 = view.window.previewRect( view );
      rect = { x0: r0.x0, y0: r0.y0, x1: r0.x1, y1: r0.y1 };
      view = view.window.mainView;
   }
   params.onlyRect = rect;
   params.onlyBrightest = rect != null;
   params.debugOut = rect ? [] : null;

   var img = view.image;
   var w = img.width, h = img.height, N = w*h;
   var nc = img.isColor ? 3 : 1;
   var log = function( s ) { console.writeln( s ); processEvents(); };

   console.writeln( "<end><cbr><b>" + TITLE + " " + VERSION + "</b>: " + view.id );
   if ( rect )
      console.writeln( "Debug mode: brightest clipped star centred in x " + rect.x0 + ".." + rect.x1 + ", y " + rect.y0 + ".." + rect.y1 );

   var chans = [];
   for ( var c = 0; c < nc; ++c )
      chans.push( readChannel( img, c ) );

   var coreMask = params.createMask ? new Uint8Array( N ) : null;
   var r = restoreImage( chans, w, h, params, log, coreMask );
   var origMax = r.origMax, total = r.restored.length;

   var s = finishChannels( chans, N );
   console.writeln( "Image scaled by " + s.toFixed( 6 ) + " to fit [0,1]" );

   var win = newFloatWindow( view.window, view.id + "_restored", chans, w, h, nc, nc == 3 );
   if ( coreMask )
      newFloatWindow( view.window, view.id + "_restored_mask", [ Float32Array.from( coreMask ) ], w, h, 1, false );

   if ( rect )
   {
      if ( params.debugOut.length == 0 )
         console.warningln( "No clipped star is centred inside the preview." );
      else
      {
         showDebugPlots( view, params.debugOut[0] );
         console.writeln( "Debug file: " + writeDebugFile( view, rect, chans, w, s, origMax, params.debugOut ) );
      }
   }
   params.onlyRect = null;
   params.onlyBrightest = false;
   params.debugOut = null;

   console.writeln( "Done: " + total + " star cores rebuilt -> " + win.mainView.id );
}

var RestoreDialog = class extends Dialog
{
   constructor()
   {
      super();
      var self = this;
      var labelWidth = this.font.width( "Wing annulus (px, 0=auto):" ) + 8;

      this.info = new Label( this );
      this.info.useRichText = true;
      this.info.wordWrapping = true;
      this.info.minWidth = 460;
      this.info.text = "<b>" + TITLE + " " + VERSION + "</b><br/>" +
         "Rebuilds clipped star cores by fitting a Moffat profile to the unsaturated wings. " +
         "Use on <b>linear</b> data only. The result is a new image.<br/>" +
         "Select a <b>preview</b> to rebuild only the brightest star in it and plot its profile before and after.";

      this.viewList = new ViewList( this );
      this.viewList.getAll();
      if ( params.view != null && !params.view.isNull )
         this.viewList.currentView = params.view;
      this.viewList.onViewSelected = function( v ) { params.view = v; };

      function num( text, lo, hi, prec, key, tip, integer )
      {
         var nc = new NumericControl( self );
         nc.label.text = text;
         nc.label.minWidth = labelWidth;
         nc.setRange( lo, hi );
         nc.slider.setRange( 0, 1000 );
         nc.setPrecision( prec );
         nc.setValue( params[key] );
         nc.toolTip = tip;
         nc.onValueUpdated = function( v ) { params[key] = integer ? Math.round( v ) : v; };
         return nc;
      }

      function combo( text, items, key, onChange )
      {
         var label = new Label( self );
         label.text = text;
         label.minWidth = labelWidth;
         label.textAlignment = TextAlign_Right | TextAlign_VertCenter;
         var cb = new ComboBox( self );
         for ( var i = 0; i < items.length; ++i )
            cb.addItem( items[i] );
         cb.currentItem = params[key];
         cb.onItemSelected = function( i ) { params[key] = i; onChange( i ); };
         var sizer = new HorizontalSizer;
         sizer.spacing = 4;
         sizer.add( label );
         sizer.add( cb, 100 );
         return sizer;
      }

      this.detectGroup = new GroupBox( this );
      this.detectGroup.title = "Detection";
      this.detectGroup.sizer = new VerticalSizer;
      this.detectGroup.sizer.margin = 6;
      this.detectGroup.sizer.spacing = 4;
      this.detectGroup.sizer.add( num( "Detection level (x max):", 0.05, 0.95, 2, "detectFraction",
         "Stars are searched above this fraction of the channel maximum." ) );
      this.detectGroup.sizer.add( num( "Plateau tolerance:", 0.001, 0.2, 3, "plateauTol",
         "Pixels within this fraction of a star's peak belong to its flat (clipped) top." ) );
      this.detectGroup.sizer.add( num( "Min plateau pixels:", 2, 100, 0, "minPlateau",
         "A star is treated as clipped when its flat top has at least this many pixels.", true ) );
      this.detectGroup.sizer.add( num( "Linearity limit (x clip):", 0.3, 0.99, 2, "linearLimit",
         "Pixels brighter than this fraction of the clip level are replaced, not used for fitting." ) );
      this.detectGroup.sizer.add( num( "Core growth (px):", 0, 10, 0, "dilate",
         "Extra pixels replaced around the untrusted core.", true ) );

      this.fwhmControl = num( "FWHM (px):", 0.5, 50, 2, "fixedFWHM", "Fixed Moffat FWHM, e.g. from DynamicPSF." );
      this.betaControl = num( "Beta:", 1.05, 10, 2, "fixedBeta", "Fixed Moffat beta, e.g. from DynamicPSF." );
      this.fwhmControl.enabled = this.betaControl.enabled = params.shapeMode == 1;

      this.fitGroup = new GroupBox( this );
      this.fitGroup.title = "Profile fit";
      this.fitGroup.sizer = new VerticalSizer;
      this.fitGroup.sizer.margin = 6;
      this.fitGroup.sizer.spacing = 4;
      this.fitGroup.sizer.add( num( "Wing annulus (px, 0=auto):", 0, 200, 0, "wingWidth",
         "Width of the ring of wing pixels used for the fit.", true ) );
      this.fitGroup.sizer.add( combo( "Profile shape:",
         [ "Fit FWHM and beta for every star", "Fixed FWHM and beta" ], "shapeMode",
         function( i ) { self.fwhmControl.enabled = self.betaControl.enabled = i == 1; } ) );
      this.fitGroup.sizer.add( this.fwhmControl );
      this.fitGroup.sizer.add( this.betaControl );

      this.outGroup = new GroupBox( this );
      this.outGroup.title = "Output";
      this.outGroup.sizer = new VerticalSizer;
      this.outGroup.sizer.margin = 6;
      this.outGroup.sizer.spacing = 4;

      this.maskCheck = new CheckBox( this );
      this.maskCheck.text = "Also create a mask of replaced pixels";
      this.maskCheck.checked = params.createMask;
      this.maskCheck.onCheck = function( c ) { params.createMask = c; };
      this.outGroup.sizer.add( this.maskCheck );

      this.okButton = new PushButton( this );
      this.okButton.text = "OK";
      this.okButton.icon = this.scaledResource( ":/icons/ok.png" );
      this.okButton.onClick = function() { self.ok(); };

      this.cancelButton = new PushButton( this );
      this.cancelButton.text = "Cancel";
      this.cancelButton.icon = this.scaledResource( ":/icons/cancel.png" );
      this.cancelButton.onClick = function() { self.cancel(); };

      this.buttons = new HorizontalSizer;
      this.buttons.spacing = 6;
      this.buttons.addStretch();
      this.buttons.add( this.okButton );
      this.buttons.add( this.cancelButton );

      this.sizer = new VerticalSizer;
      this.sizer.margin = 8;
      this.sizer.spacing = 6;
      this.sizer.add( this.info );
      this.sizer.add( this.viewList );
      this.sizer.add( this.detectGroup );
      this.sizer.add( this.fitGroup );
      this.sizer.add( this.outGroup );

      this.debugLabel = new Label( this );
      this.debugLabel.text = "Debug folder:";
      this.debugLabel.minWidth = labelWidth;
      this.debugLabel.textAlignment = TextAlign_Right | TextAlign_VertCenter;
      this.debugEdit = new Edit( this );
      this.debugEdit.text = params.debugDir;
      this.debugEdit.toolTip = "Where debug files go when a preview is selected.";
      this.debugEdit.onEditCompleted = function() { params.debugDir = self.debugEdit.text.trim(); };
      this.debugButton = new ToolButton( this );
      this.debugButton.icon = this.scaledResource( ":/browser/select-file.png" );
      this.debugButton.toolTip = "Select the debug folder.";
      this.debugButton.onClick = function()
      {
         var d = new GetDirectoryDialog;
         d.caption = "Debug folder";
         d.initialPath = params.debugDir;
         if ( d.execute() )
         {
            params.debugDir = d.directory;
            self.debugEdit.text = d.directory;
         }
      };
      this.debugSizer = new HorizontalSizer;
      this.debugSizer.spacing = 4;
      this.debugSizer.add( this.debugLabel );
      this.debugSizer.add( this.debugEdit, 100 );
      this.debugSizer.add( this.debugButton );
      this.sizer.add( this.debugSizer );
      this.sizer.add( this.buttons );

      this.windowTitle = TITLE;
      this.adjustToContents();
   }
};

function main()
{
   console.show();
   var w = ImageWindow.activeWindow;
   if ( !w.isNull )
      params.view = w.mainView;

   var dialog = new RestoreDialog();
   if ( !dialog.execute() )
      return;

   var view = params.view;
   if ( view == null || view.isNull )
   {
      new MessageBox( "No image selected.", TITLE, StdIcon_Error, StdButton_Ok ).execute();
      return;
   }
   var t0 = Date.now();
   processView( view );
   console.writeln( "Elapsed: " + ( ( Date.now() - t0 )/1000 ).toFixed( 1 ) + " s" );
}

try
{
   main();
}
catch ( e )
{
   var msg = e && e.message ? e.message : String( e );
   console.criticalln( TITLE + ": " + msg );
   new MessageBox( msg, TITLE, StdIcon_Error, StdButton_Ok ).execute();
}
